"""Read CTD casts from different instruments into one shape.

Every reader returns ``(data, meta)``:

* ``data`` — a DataFrame using the AML-CTD-Tools column names, so the notebooks work unchanged:
  ``Depth`` (m), ``Pressure`` (dbar), ``TempCT`` (in-situ temperature, ITS-90, °C — the AML's own
  name, despite the "CT"), ``Salinity`` (practical salinity) and ``DO`` (µmol L⁻¹). Anything else
  the file carries is kept under its own name.
* ``meta`` — a dict: ``format``, ``file``, ``time`` (a ``datetime``), ``lat``, ``lon`` (decimal
  degrees, NaN without a fix), ``station`` and ``binned`` (True when the file is already a
  processed, depth-binned downcast, so it must not be trimmed or time-smoothed again).

Formats:

* ``aml``  — AML-6 ``.aml`` files, raw 20 Hz. ``read_aml`` returns the full record; use
  ``trim_downcast`` to keep the first downcast (``load_casts`` does this for you).
* ``ios``  — Institute of Ocean Sciences "IOS Header" files (e.g. Line P ``.ctd`` / ``.ctd.txt``),
  already processed and binned.
* ``cnv``  — Sea-Bird ``.cnv`` files, through ``seabird.py`` from the EOSC 473 CTD archive
  (``Past_CTD_data/``). Put its folder on ``sys.path`` or copy ``seabird.py`` beside this file.

``read_cast(path)`` picks the reader from the file's first lines, not from its extension.
``add_teos10(data, lat, lon)`` adds ``p``, ``SA``, ``CT`` and ``sigma0``.
"""
import re
from datetime import datetime
from io import StringIO
from pathlib import Path

import gsw
import numpy as np
import pandas as pd

UMOL_PER_ML_O2 = 44.661   # µmol per mL of O2 at STP: mL/L × 44.661 = µmol/L (García & Gordon 1992)

DEFAULT_GLOBS = ['*.aml', '*.ctd', '*.ctd.txt', '*.cnv']


# ───────────────────────────────────────────────────────────── format detection
def sniff_format(path):
    """Return 'aml', 'ios' or 'cnv' from the first lines of the file."""
    with open(path, encoding='latin-1') as fh:
        head = [next(fh, '') for _ in range(40)]
    text = ''.join(head)
    if 'IOS HEADER' in text:
        return 'ios'
    if text.lstrip().startswith('* Sea-Bird') or '# nquan' in text or '*END*' in text:
        return 'cnv'
    if '[' in text and ('MeasurementMetadata' in text or 'Instrument' in text
                        or Path(path).suffix.lower() == '.aml'):
        return 'aml'
    if Path(path).suffix.lower() == '.aml':
        return 'aml'
    raise ValueError(f'{Path(path).name}: not a recognised CTD file (AML, IOS Header or Sea-Bird .cnv).')


def read_cast(path, **kwargs):
    """Read one cast with the right reader. Returns (data, meta)."""
    fmt = sniff_format(path)
    return {'aml': read_aml, 'ios': read_ios, 'cnv': read_cnv}[fmt](path, **kwargs)


# ───────────────────────────────────────────────────────────── AML
def _to_float(s):
    try:
        return float(str(s).strip())
    except ValueError:
        return float('nan')


_AML_STAMP = re.compile(r'(\d{4}-\d{2}-\d{2})_(\d{2}-\d{2}-\d{2})')


def read_aml(path, **_):
    """Read an AML-6 .aml file (full record, not trimmed)."""
    path = Path(path)
    nameline = header = None
    cols, lat_str, lon_str = [], 'nan', 'nan'
    with open(path, encoding='latin-1') as fh:
        for i, line in enumerate(fh):
            if 'MeasurementMetadata' in line:
                nameline = i
            elif 'MeasurementData' in line:
                header = i
            elif nameline is not None and i == nameline + 1:
                cols = line.strip().split('=', 1)[1].split(',')
            elif 'GPSLatitude=' in line:
                lat_str = line.split('=', 1)[1].strip()
            elif 'GPSLongitude=' in line:
                lon_str = line.split('=', 1)[1].strip()
    if header is None or not cols:
        raise ValueError(f'{path.name}: no MeasurementMetadata/MeasurementData block.')
    data = pd.read_csv(path, header=header, names=cols)
    m = _AML_STAMP.search(path.name)
    time = datetime.strptime(' '.join(m.groups()), '%Y-%m-%d %H-%M-%S') if m else None
    meta = dict(format='aml', file=path.name, time=time, lat=_to_float(lat_str),
                lon=_to_float(lon_str), station=None, binned=False)
    return data, meta


def trim_downcast(data, surface_threshold=1.0):
    """Keep only the first downcast: drop the surface soak and everything after the first ascent."""
    # When depth drops more than 2 m below its running maximum the instrument has started
    # ascending; the deepest point before that is the end of the downcast, so a deeper second
    # pass does not pull the intervening upcast into the record.
    running_max = data['Depth'].expanding().max()
    ascending = (running_max - data['Depth']) > 2.0
    if ascending.any():
        first_ascent = ascending.index[ascending.to_numpy().argmax()]
        maxdepth_idx = data.loc[:first_ascent, 'Depth'].idxmax()
    else:
        maxdepth_idx = data['Depth'].idxmax()
    pre_max = data.loc[:maxdepth_idx]
    near_surface = pre_max[pre_max['Depth'] < surface_threshold]
    cast_start = near_surface.index[-1] if len(near_surface) > 0 else pre_max.index[0]
    return data.loc[cast_start:maxdepth_idx].copy()


# ───────────────────────────────────────────────────────────── IOS Header
_IOS_NAMES = {                    # IOS channel name -> house name; first match wins
    'Pressure': 'Pressure',
    'Depth': 'Depth',
    'Temperature:Primary': 'TempCT',
    'Temperature': 'TempCT',
    'Salinity:T0:C0': 'Salinity',
    'Salinity': 'Salinity',
    'Conductivity:Primary': 'Cond',
    'Conductivity': 'Cond',
}


def _deg_min(s):
    """'48  39.05000 N  ! (deg min)' -> 48.6508; NaN if absent."""
    m = re.match(r'\s*(\d+)\s+([\d.]+)\s*([NSEW])', s or '')
    if not m:
        return float('nan')
    v = int(m.group(1)) + float(m.group(2)) / 60
    return -v if m.group(3) in 'SW' else v


def read_ios(path, **_):
    """Read an IOS Header CTD file (processed, binned downcast)."""
    path = Path(path)
    lines = path.read_text(encoding='latin-1').splitlines()
    try:
        end = next(i for i, l in enumerate(lines) if l.startswith('*END OF HEADER'))
    except StopIteration:
        raise ValueError(f'{path.name}: no *END OF HEADER line.') from None
    head = lines[:end]

    def field(key):
        for l in head:
            if l.strip().startswith(key) and ':' in l:
                return l.split(':', 1)[1].strip()
        return None

    def table(title):
        start = next(i for i, l in enumerate(head) if f'$TABLE: {title}' in l)
        rows = []
        for l in head[start + 1:]:
            if l.strip().startswith('$END'):
                break
            if l.strip() and not l.strip().startswith('!'):
                rows.append(l)
        return rows

    names, units = [], []
    for r in table('CHANNELS'):
        m = re.match(r"\s*\d+\s+(\S+)\s+('[^']*'|\S+)", r)
        names.append(m.group(1))
        units.append(m.group(2).strip("'"))
    widths, pads = [], []
    for r in table('CHANNEL DETAIL'):
        f = re.findall(r"'[^']*'|\S+", r)            # No Pad Start Width Format Type Decimals
        pads.append(f[1].strip("'").strip())
        widths.append(int(f[3]))
    if len(widths) != len(names):
        raise ValueError(f'{path.name}: CHANNELS and CHANNEL DETAIL tables disagree.')

    # Duplicate channel names (two oxygen channels) get their units appended.
    cols = [f'{n} [{u}]' if names.count(n) > 1 else n for n, u in zip(names, units)]
    raw = pd.read_fwf(StringIO('\n'.join(lines[end + 1:])), widths=widths, names=cols,
                      header=None)
    for c, pad in zip(cols, pads):
        if pad:
            raw.loc[np.isclose(raw[c], float(pad)), c] = np.nan

    data = pd.DataFrame(index=raw.index)
    used = set()
    for ios_name, house in _IOS_NAMES.items():
        if house in data:
            continue
        for c in cols:
            if c.split(' [')[0] == ios_name and c not in used:
                data[house] = raw[c]
                used.add(c)
                break
    # Oxygen: the AML reports µmol/L, so prefer mL/L (exact conversion) over µmol/kg.
    ox_ml = [c for c in cols if c.startswith('Oxygen') and 'ml/l' in c.lower()]
    ox_kg = [c for c in cols if c.startswith('Oxygen') and 'umol/kg' in c.lower()]
    if ox_ml:
        data['DO'] = raw[ox_ml[0]] * UMOL_PER_ML_O2
        used.add(ox_ml[0])
    if ox_kg:
        data['DO_umolkg'] = raw[ox_kg[0]]
        used.add(ox_kg[0])
    for c in cols:
        if c not in used:
            data[c] = raw[c]
    if 'Depth' not in data and 'Pressure' in data:
        lat = _deg_min(field('LATITUDE'))
        data['Depth'] = -gsw.z_from_p(data['Pressure'], lat if np.isfinite(lat) else 45.0)

    start = field('START TIME')                 # 'UTC 2024/05/02 02:36:08.000'
    m = re.search(r'(\d{4}/\d{2}/\d{2}) (\d{2}:\d{2}:\d{2})', start or '')
    time = datetime.strptime(' '.join(m.groups()), '%Y/%m/%d %H:%M:%S') if m else None
    meta = dict(format='ios', file=path.name, time=time, lat=_deg_min(field('LATITUDE')),
                lon=_deg_min(field('LONGITUDE')), station=field('STATION'), binned=True,
                mission=field('MISSION'), instrument=field('MODEL'))
    return data, meta


# ───────────────────────────────────────────────────────────── Sea-Bird .cnv
def read_cnv(path, **_):
    """Read a Sea-Bird .cnv file through seabird.py (EOSC 473 CTD archive)."""
    try:
        import seabird
    except ImportError:
        raise ImportError('Reading .cnv files needs seabird.py from Past_CTD_data/: add that folder '
                          'to sys.path or copy seabird.py beside ctd_readers.py.') from None
    cast = seabird.read_cnv(path)
    data = seabird.to_house(cast)
    # Binned if the processing stage or the file's history says so (Sea-Bird BinAvg).
    binned = 'bin' in (cast.stage or '').lower() or 'binavg' in Path(path).read_text(
        encoding='latin-1', errors='ignore')[:20000].lower()
    meta = dict(format='cnv', file=Path(path).name, time=cast.time, lat=cast.latitude,
                lon=cast.longitude, station=cast.station or None, binned=binned)
    return data, meta


# ───────────────────────────────────────────────────────────── loading several casts
def cast_time(path):
    """Cast start time without reading the data block (for sorting); None if unknown."""
    m = _AML_STAMP.search(Path(path).name)
    if m:
        return datetime.strptime(' '.join(m.groups()), '%Y-%m-%d %H-%M-%S')
    try:
        return read_cast(path)[1]['time']
    except Exception:
        return None


def find_casts(folders, globs=DEFAULT_GLOBS):
    """Every cast file matching `globs` (case-insensitive) in `folders`, sorted by start time."""
    from fnmatch import fnmatch
    files = {p for d in folders if Path(d).is_dir() for p in Path(d).iterdir()
             if p.is_file() and any(fnmatch(p.name.lower(), g.lower()) for g in globs)}
    return [str(p) for p in sorted(files, key=lambda p: (cast_time(p) or datetime.max, p.name))]


def load_casts(file_list, surface_threshold=1.0, trim_axes=None):
    """Read, trim (raw casts only) and stack casts.

    Returns ``df`` (all casts, with a ``profile`` column), ``dfs`` (one per cast), ``lons``,
    ``lats`` and ``metas``. If ``trim_axes`` is a pair of matplotlib axes, raw casts are drawn
    on them before and after trimming.
    """
    dfs, metas = [], []
    for idx, path in enumerate(file_list):
        data, meta = read_cast(path)
        if not meta['binned']:
            if trim_axes is not None:
                trim_axes[0].plot(data['Depth'].values)
            data = trim_downcast(data, surface_threshold)
            if trim_axes is not None:
                trim_axes[1].plot(data['Depth'].values, label=idx)
        data['file'] = (meta['time'].strftime('%H-%M-%S') if meta['format'] == 'aml' and meta['time']
                        else Path(path).name)
        data['profile'] = idx
        dfs.append(data)
        metas.append(meta)
    if not dfs:
        raise ValueError('No casts to load: file_list is empty.')
    df = pd.concat(dfs, ignore_index=True)
    return df, dfs, [m['lon'] for m in metas], [m['lat'] for m in metas], metas


# ───────────────────────────────────────────────────────────── TEOS-10
def add_teos10(data, lat, lon):
    """Add p (from depth), SA, CT and sigma0. `lat`/`lon` may be scalars or columns."""
    data['p'] = gsw.p_from_z(-data['Depth'], lat)
    data['SA'] = gsw.SA_from_SP(data['Salinity'], data['p'], lon, lat)
    data['CT'] = gsw.CT_from_t(data['SA'], data['TempCT'], data['p'])
    data['sigma0'] = gsw.sigma0(data['SA'], data['CT'])
    return data
