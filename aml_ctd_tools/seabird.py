"""Reader for Sea-Bird ASCII .cnv files, for the Bamfield CTD archive.

A Python port of ``ctd_rd.m`` (Signell 1998; Pawlowicz 1999; Fox 2011), which is the MATLAB
reader that has been used on this archive since it started. The header decoding follows that
script closely so the two give the same answers.

Two things are deliberately different.

**Column names.** ``read_cnv`` returns the Sea-Bird short names unchanged, and ``to_house``
renames the ones the course cares about to the names the AML-CTD scripts use --
``Depth``, ``TempCT``, ``Salinity``, ``DO`` -- so that every plotting function written against
the AML casts works on these without modification. Note that ``TempCT`` is the *in-situ*
temperature in both cases, despite the name; this module preserves that (mis)convention rather
than quietly fixing it, because the session data dictionaries already explain it.

**Oxygen units.** The archive carries oxygen as ml/l or as umol/kg depending on the year and
the derive step. ``to_house`` converts either to **umol/L**, which is what the AML optode
reports and what the curated session CSVs use.

Usage
-----
    from aml_ctd_tools import seabird
    cast = seabird.read_cnv(path)                 # one cast
    df   = seabird.load_archive("ALLCTD")         # every final-stage cast, one long frame
    seabird.plot_profiles(df)                     # same figure the AML scripts draw
"""

from __future__ import annotations

import datetime as _dt
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------------------
# Header decoding
# --------------------------------------------------------------------------------------

#: Sea-Bird processing stages, in the order SBE Data Processing applies them. The archive
#: uses these as directory names, with some spelling drift between years.
STAGES = {
    "1_cnv": 1, "cnv": 1,
    "1.5_section": 2,
    "2_filter": 3, "2_filt": 3, "3_filter": 3,
    "3_align": 4, "2_align": 4,
    "4_derive": 5,
    "4a_deriveTEOS10": 6, "4b_teos10derive": 6,
    "4b_deriveTEOS_10": 6, "4_deriveTEOS_10": 6,
    "5_bin": 7, "6_bin": 7,
}

_MONTHS = {m.lower(): i for i, m in enumerate(
    ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
     "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], start=1)}


def _after_keyword(line: str, keyword: str) -> str:
    """Return what follows *keyword* in a header line, whatever separates them.

    The hand-typed ``**`` headers use ``:``, ``=`` or nothing at all, and the spelling of the
    keyword itself drifts (``Comments``/``comment``). Splitting on the keyword rather than on
    a delimiter copes with all three.
    """
    match = re.search(keyword[:5] + r"\w*", line, re.I)
    body = line[match.end():] if match else line
    return body.lstrip(" \t:=").strip()


def _dms(text: str, positive: str) -> float | None:
    """Decode a latitude or longitude written as dd, dd mm.mmm or dd mm ss."""
    nums = [float(x) for x in re.findall(r"[-+]?\d+\.?\d*", text)]
    if not nums:
        return None
    sign = 1.0 if positive in text.upper() else -1.0
    if len(nums) == 1:
        value = nums[0]
    elif len(nums) == 2:
        value = nums[0] + nums[1] / 60.0
    elif len(nums) >= 3:
        value = nums[0] + nums[1] / 60.0 + nums[2] / 3600.0
    else:
        return None
    return sign * abs(value)


def _timestamp(text: str) -> _dt.datetime | None:
    """Decode the several date formats the archive's headers use.

    Seen in this archive: ``Feb 19 2009 11:22:56``, ``February 19 2009 11:22``,
    ``19 Feb 2014 10:28``, ``Feb 24 2017 09.45`` (a typed-in dot for the colon), and
    bare dates with no time at all.
    """
    text = text.split("=", 1)[-1] if "=" in text else text
    text = text.replace("[Instrument's time stamp, header]", "")
    # A hand-typed 09.45 where 09:45 was meant.
    text = re.sub(r"(\d{1,2})\.(\d{2})\s*$", r"\1:\2", text.strip())

    month = day = year = None
    for token in re.findall(r"[A-Za-z]+", text):
        key = token[:3].lower()
        if key in _MONTHS:
            month = _MONTHS[key]
            break
    nums = re.findall(r"\b\d{1,4}\b", text.split(":")[0] if ":" in text else text)
    for n in nums:
        if len(n) == 4 and year is None:
            year = int(n)
    for n in nums:
        if len(n) != 4 and day is None and 1 <= int(n) <= 31:
            day = int(n)
    if not (month and day and year):
        return None

    hh = mm = ss = 0
    clock = re.search(r"(\d{1,2}):(\d{2})(?::(\d{2}))?", text)
    if clock:
        hh, mm = int(clock.group(1)), int(clock.group(2))
        ss = int(clock.group(3) or 0)
    try:
        return _dt.datetime(year, month, day, hh % 24, mm % 60, ss % 60)
    except ValueError:
        return None


@dataclass
class Cast:
    """One CTD cast: the data, and everything the header said about it."""

    data: pd.DataFrame
    path: str = ""
    station: str = ""
    cruise: str = ""
    comments: str = ""
    model: str = ""
    temp_sn: str = ""
    cond_sn: str = ""
    sounding_m: float = np.nan
    latitude: float = np.nan
    longitude: float = np.nan
    time: _dt.datetime | None = None
    tzone: str = "unknown"
    interval: str = ""
    bad_flag: float = -9.99e-29
    names: list[str] = field(default_factory=list)
    longnames: dict[str, str] = field(default_factory=dict)
    spans: dict[str, tuple[float, float]] = field(default_factory=dict)
    year: int | None = None
    stage: str = ""

    @property
    def cast_id(self) -> str:
        return Path(self.path).stem

    def __repr__(self) -> str:                       # pragma: no cover - cosmetic
        when = self.time.strftime("%Y-%m-%d %H:%M") if self.time else "no time"
        return (f"<Cast {self.cast_id} station={self.station!r} {when} "
                f"n={len(self.data)} vars={len(self.names)}>")


def read_cnv(path, keep_bad: bool = False) -> Cast:
    """Read one Sea-Bird ``.cnv`` file and return a :class:`Cast`.

    The files are ISO-8859 with CRLF terminators (the degree sign in ``sigma-<deg>00`` is the
    offending byte), so they are decoded as latin-1 throughout. Reading them as UTF-8 raises,
    and reading them as bytes makes every header test awkward.

    Values equal to the header's ``bad_flag`` become ``NaN`` unless *keep_bad* is set.
    """
    path = str(path)
    raw = Path(path).read_text(encoding="latin-1", errors="replace")
    lines = raw.replace("\r\n", "\n").replace("\r", "\n").split("\n")

    cast = Cast(data=pd.DataFrame(), path=path)
    names: dict[int, str] = {}
    longnames: dict[int, str] = {}
    spans: dict[int, tuple[float, float]] = {}
    header_rows = 0
    upload_time = typed_time = start_time = None

    typed_keys: set[str] = set()
    second_block = False
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("*END*"):
            header_rows = i + 1
            break
        low = stripped.lower()
        # Some 2016 files repeat the '**' block, with a stale 2013 Sakinaw template after the
        # real one. Read the first block only: a repeated field marks the start of the second.
        if stripped.startswith("**"):
            low = re.sub(r"^\*\*\s*", "** ", low)     # '**Station:' as well as '** Station:'
            key = re.match(r"\*\*\s*([a-z]+)", low)
            key = key.group(1) if key else ""
            second_block = second_block or key in typed_keys
            typed_keys.add(key)
            if second_block:
                continue

        # -- the '**' block: typed in by hand on deck, and the only source of station names.
        #    Three delimiter styles are in use across the years -- "** Station: s4",
        #    "** Station = s4" and, in 1999, a bare "** station A1".
        if low.startswith("** station"):
            cast.station = _after_keyword(stripped, "station")
        elif low.startswith("** cruise"):
            cast.cruise = _after_keyword(stripped, "cruise")
        elif low.startswith("** comment"):
            cast.comments = _after_keyword(stripped, "comments")
        elif low.startswith("** depth"):
            body = _after_keyword(stripped, "depth")
            found = re.findall(r"[-+]?\d+\.?\d*", body)
            if found:
                cast.sounding_m = float(found[0])
                if re.search(r"\bft\b|feet", body, re.I):
                    cast.sounding_m *= 0.3048
        # Position comes only from the hand-typed header or from NMEA. The derive step writes
        # "# DeriveTEOS_10_latitude_source: user entered 48.0000" -- a rounded placeholder
        # that would otherwise overwrite the real fix and put every cast on the same spot.
        elif (stripped.startswith("**") or low.startswith("* nmea")) and "latitude" in low:
            value = _dms(_after_keyword(stripped, "latitude"), "N")
            if value is not None:
                cast.latitude = value
        elif (stripped.startswith("**") or low.startswith("* nmea")) and "longitude" in low:
            value = _dms(_after_keyword(stripped, "longitude"), "E")
            if value is not None:
                cast.longitude = value

        # -- time, in increasing order of trustworthiness
        elif low.startswith("* system upload"):
            upload_time = _timestamp(stripped)
        elif low.startswith("# start_time"):
            start_time = _timestamp(stripped)
        elif stripped.startswith("**") and "time" in low:
            typed_time = _timestamp(stripped)
            for zone in ("PST", "PDT", "UTC", "EST", "EDT"):
                if zone in stripped:
                    cast.tzone = zone

        # -- instrument identity
        elif low.startswith("* sea-bird"):
            match = re.search(r"Sea-Bird\s+(.*?)\s+Data File", stripped, re.I)
            if match:
                cast.model = match.group(1).strip()
        elif low.startswith("* temperature sn"):
            cast.temp_sn = stripped.split("=", 1)[-1].strip()
        elif low.startswith("* conductivity sn"):
            cast.cond_sn = stripped.split("=", 1)[-1].strip()

        # -- the '#' block, written by SBE Data Processing
        elif stripped.startswith("# name"):
            match = re.match(r"#\s*name\s+(\d+)\s*=\s*(.*)", stripped)
            if match:
                index = int(match.group(1))
                body = match.group(2)
                short, _, long = body.partition(":")
                names[index] = short.strip()
                longnames[index] = long.strip() or short.strip()
        elif stripped.startswith("# span"):
            match = re.match(r"#\s*span\s+(\d+)\s*=\s*(.*)", stripped)
            if match:
                found = [float(x) for x in
                         re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", match.group(2))]
                if len(found) >= 2:
                    spans[int(match.group(1))] = (found[0], found[1])
        elif stripped.startswith("# interval"):
            cast.interval = stripped.split("=", 1)[-1].strip()
        elif stripped.startswith("# bad_flag"):
            try:
                cast.bad_flag = float(stripped.split("=", 1)[-1].strip())
            except ValueError:
                pass
    else:
        header_rows = len(lines)

    cast.time = start_time or typed_time or upload_time
    if cast.time is None and upload_time:
        cast.time = upload_time
    cast.year = cast.time.year if cast.time else None
    cast.stage = next((p for p in Path(path).parts[::-1] if p in STAGES), "")

    # Names must be dense and in order; a file with no '# name' block is pre-DatCnv junk.
    # Some years repeat a name (bamfield15 lists sal00 twice); pandas will not take that, so
    # the repeats are suffixed rather than dropped -- the columns hold different numbers.
    ordered, seen = [], {}
    for k in sorted(names):
        name = names[k]
        if name in seen:
            seen[name] += 1
            name = f"{name}_{seen[name]}"
        else:
            seen[name] = 1
        ordered.append(name)
        names[k] = name
    cast.names = ordered
    cast.longnames = {names[k]: longnames[k] for k in sorted(names)}
    cast.spans = {names[k]: spans[k] for k in sorted(names) if k in spans}

    body = "\n".join(lines[header_rows:])
    if ordered and body.strip():
        frame = pd.read_csv(
            pd.io.common.StringIO(body), sep=r"\s+", header=None,
            names=ordered, engine="python", comment="*",
            on_bad_lines="skip", dtype=float,
        )
        if not keep_bad:
            frame = frame.mask(np.isclose(frame, cast.bad_flag, rtol=1e-6))
        cast.data = frame.reset_index(drop=True)
    return cast


# --------------------------------------------------------------------------------------
# House column names: the ones the AML-CTD scripts and the session CSVs already use
# --------------------------------------------------------------------------------------

#: Sea-Bird short name -> the name the course uses. Matching is case-insensitive and tries
#: the whole name first, then each regex, so a year with an unseen variant still lands.
_HOUSE_PATTERNS = [
    (r"^dep[sf]m$|^depth", "Depth"),                        # Depth [salt water, m]
    (r"^pr$|^prdm$|^prsm$|^prm$|^prdM$|^pressure", "Pressure"),   # Pressure [db]
    (r"^t\d*(90c|68c|90|68)$|^tv\d*90c$|^tnc90c$|^t4990c$", "TempCT"),  # in-situ temperature
    (r"^potemp", "TempPotential"),
    (r"^gsw_ct|^gsw_pt", "TempConservative"),
    (r"^sal\d*$", "Salinity"),                              # practical salinity, PSS-78
    (r"^gsw_sa", "SalinityAbsolute"),
    (r"^gsw_sr", "SalinityReference"),
    (r"^c\d*ms/cm$|^c\d*s/m$|^cond", "Conductivity"),
    (r"^sbeox\d*ml/l$|^oxsolml/l$|^oxml/l$", "DO_mll"),
    (r"^sbeox\d*mm/kg$|^sbeox\d*umol/kg$", "DO_umolkg"),
    (r"^sbeox\d*ps$|^oxsat", "DO_sat"),
    (r"^sbeox\d*v$|^oxc$", "DO_volts"),                     # SBE43 raw volts / oxygen current
    (r"^oxt", "DO_temp"),                                   # oxygen sensor thermistor
    (r"^fleco|^flsp$|^flc$|^wetstar|^flscufa|^fl$|^chl", "Fluorescence"),
    (r"^turbwet|^obs\d*$|^seaturbmtr|^turb", "Turbidity"),
    (r"^xmiss|^cstartr", "Transmission"),
    (r"^par$|^par/|^cpar", "PAR"),
    (r"^spar", "SPAR"),
    (r"^sigma-", "Sigma0"),
    (r"^gsw_sigma", "Sigma0_TEOS10"),
    (r"^density\d*$|^gsw_density", "Density"),
    (r"^ph$", "pH"),
    (r"^altm$|^altf$", "Altimeter"),
    (r"^dz/dt", "DescentRate"),
    (r"^scan$", "scan"),
    (r"^times$|^timem$", "elapsed_s"),
    (r"^nbin$", "nbin"),
    (r"^flag$", "flag"),
]

#: ml/l of O2 -> umol/L. 1 ml/l = 1000/22.3916 umol/L at STP (Garcia & Gordon 1992).
ML_PER_L_TO_UMOL_PER_L = 1000.0 / 22.3916


def house_name(short: str) -> str:
    """Map one Sea-Bird short name to the course's name, or return it unchanged."""
    key = short.strip().lower()
    for pattern, target in _HOUSE_PATTERNS:
        if re.match(pattern, key):
            return target
    return short.strip()


def to_house(cast: Cast, latitude: float | None = None) -> pd.DataFrame:
    """Return *cast*'s data under the course's column names.

    Guarantees, where the inputs allow it:

    ``Depth``     metres, positive down. Derived from pressure with ``gsw.z_from_p`` if the
                  file carries no depth channel.
    ``TempCT``    in-situ temperature, degC (ITS-90). The AML files use this name for the same
                  quantity, so the two archives plot together.
    ``Salinity``  practical salinity (PSS-78), dimensionless.
    ``DO``        umol/L, converted from whichever of ml/l or umol/kg the file carries.
    """
    if cast.data.empty:
        return cast.data.copy()

    frame = cast.data.rename(columns={c: house_name(c) for c in cast.data.columns})
    frame = frame.loc[:, ~frame.columns.duplicated()]

    # Casts before about 2003 report IPTS-68. Rescale so every year is on ITS-90.
    legacy = [c for c in cast.data.columns if re.match(r"^t\d*68", c.lower())]
    if legacy and "TempCT" in frame:
        frame["TempCT"] = frame["TempCT"] / 1.00024

    if "Depth" not in frame and "Pressure" in frame:
        lat = latitude if latitude is not None else cast.latitude
        if not np.isfinite(lat):
            lat = 48.85                                  # Barkley Sound, close enough for z(p)
        try:
            import gsw
            frame["Depth"] = -gsw.z_from_p(frame["Pressure"].to_numpy(), lat)
        except Exception:
            frame["Depth"] = frame["Pressure"] * 0.9917   # ~1 db = 0.9917 m at this latitude

    if "DO" not in frame:
        if "DO_mll" in frame:
            frame["DO"] = frame["DO_mll"] * ML_PER_L_TO_UMOL_PER_L
        elif "DO_umolkg" in frame and "Sigma0" in frame:
            frame["DO"] = frame["DO_umolkg"] * (1000.0 + frame["Sigma0"]) / 1000.0

    return frame


# --------------------------------------------------------------------------------------
# Walking the archive
# --------------------------------------------------------------------------------------

def find_casts(root, stage: str = "bin", pattern: str = "*.cnv") -> list[str]:
    """List the ``.cnv`` files under *root*.

    ``stage="bin"`` -- the default -- takes only the depth-binned product, the ``5_bin`` and
    ``6_bin`` directories. This is the finished cast: filtered, aligned, derived and averaged
    into depth bins. Everything earlier in the chain is working material. The unprocessed
    ``1_cnv`` files are five to twenty times larger, carry the soak and the upcast, and have
    no derived quantities, so reading them is both slower and wrong.

    The cost is the first three field schools. **1999, 2001 and 2002 were never binned**, so
    ``stage="bin"`` returns nothing for them; ``stage="final"`` takes the furthest stage each
    instrument directory reached, which recovers those years from their ``4_derive`` output at
    the price of mixing processing levels. ``stage="all"`` returns every file; any other value
    is matched against the directory name (``"4_derive"``, ``"3_align"``).
    """
    root = Path(root)
    suffix = pattern.rsplit(".", 1)[-1].lower()
    files = sorted(str(p) for p in root.rglob("*")
                   if p.is_file() and p.suffix.lower() == f".{suffix}"
                   and not p.name.startswith("._"))
    if stage == "all":
        return files
    if stage == "bin":
        return [f for f in files
                if any(p in ("5_bin", "6_bin") for p in Path(f).parts)]
    if stage != "final":
        return [f for f in files if stage in Path(f).parts]

    by_group: dict[str, list[str]] = {}
    for f in files:
        parts = Path(f).parts
        stage_dirs = [p for p in parts if p in STAGES]
        if not stage_dirs:
            by_group.setdefault(str(Path(f).parent), []).append(f)
            continue
        last = len(parts) - 1 - parts[::-1].index(stage_dirs[-1])
        by_group.setdefault(os.path.join(*parts[:last]), []).append(f)

    kept: list[str] = []
    for group, members in by_group.items():
        best = max((STAGES.get(
            next((p for p in Path(m).parts[::-1] if p in STAGES), ""), 0)) for m in members)
        kept += [m for m in members
                 if STAGES.get(next((p for p in Path(m).parts[::-1] if p in STAGES), ""), 0)
                 == best]
    return sorted(kept)


def load_archive(root, stage: str = "bin", house: bool = True,
                 downcast_only: bool = False, verbose: bool = False, paths=None
                 ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read every cast under *root* into one long frame plus a cast inventory.

    Returns ``(data, inventory)``. *data* carries a ``profile`` column -- the cast id, which is
    the filename stem -- exactly as the AML import does, so ``data.groupby("profile")`` drives
    the same plotting loops. *inventory* has one row per cast with the header metadata.

    A cast that cannot be read is recorded in the inventory with ``ok=False`` and its error,
    and is left out of *data*; with 5,000 files across 26 years, a handful always fail.
    *paths*, if given, replaces the walk: read exactly these files (paths in the inventory are
    still relative to *root*).
    """
    frames, rows = [], []
    for path in (paths if paths is not None else find_casts(root, stage=stage)):
        try:
            cast = read_cnv(path)
            frame = to_house(cast) if house else cast.data.copy()
            if frame.empty:
                raise ValueError("header only - no data rows in file")
            if downcast_only and "Depth" in frame:
                frame = frame.loc[: int(frame["Depth"].idxmax())]
            frame.insert(0, "profile", cast.cast_id)
            frames.append(frame)
            rows.append(dict(
                profile=cast.cast_id, path=os.path.relpath(path, root),
                year=cast.year, time=cast.time, station=cast.station, cruise=cast.cruise,
                latitude=cast.latitude, longitude=cast.longitude,
                sounding_m=cast.sounding_m, model=cast.model, stage=cast.stage,
                n=len(frame), max_depth=float(frame["Depth"].max())
                if "Depth" in frame else np.nan,
                variables=";".join(c for c in frame.columns if c != "profile"),
                comments=cast.comments, ok=True, error=""))
        except Exception as exc:                                  # noqa: BLE001
            rows.append(dict(profile=Path(path).stem,
                             path=os.path.relpath(path, root), ok=False, error=str(exc)))
            if verbose:
                print(f"  ! {path}: {exc}")

    data = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    inventory = pd.DataFrame(rows)
    if not inventory.empty and "profile" in inventory:
        # Cast ids repeat between years (bam03025 is unique, 0001 is not). Make them unique.
        duplicated = inventory["profile"].duplicated(keep=False) & inventory["ok"].fillna(False)
        if duplicated.any():
            suffix = inventory.loc[duplicated, "path"].map(
                lambda p: next(q for q in Path(p).parts
                               if q not in ("ALLCTD", "reprocessed_0.5m")))
            renamed = inventory.loc[duplicated, "profile"] + "@" + suffix
            mapping = dict(zip(inventory.loc[duplicated, "path"], renamed))
            inventory.loc[duplicated, "profile"] = renamed.to_numpy()
            if not data.empty:
                lookup = {Path(k).stem: v for k, v in mapping.items()}
                data["profile"] = data["profile"].map(lambda p: lookup.get(p, p))
    return data, inventory


# --------------------------------------------------------------------------------------
# Plotting -- deliberately the same functions the AML-CTD scripts use
# --------------------------------------------------------------------------------------

def _style():
    import matplotlib.pyplot as plt
    path = Path.home() / "Python" / "mpl_styles" / "publication.mplstyle"
    if path.exists():
        plt.style.use(str(path))
    return plt


def plot_profiles(df: pd.DataFrame, variables=None, by: str = "profile",
                  depth: str = "Depth", legend: bool = True, colors=None, axs=None):
    """One panel per variable, every profile overplotted, depth increasing downwards.

    This is the AML scripts' survey figure: it groups by *by*, loops the remaining columns and
    plots each against depth. Passing an AML frame or a Sea-Bird frame gives the same figure,
    which is the point of ``to_house``.
    """
    plt = _style()
    skip = {by, depth, "file", "scan", "nbin", "flag", "elapsed_s", "Date", "Time"}
    if variables is None:
        variables = [c for c in df.columns
                     if c not in skip and pd.api.types.is_numeric_dtype(df[c])
                     and df[c].notna().any()]
    if axs is None:
        _, axs = plt.subplots(ncols=len(variables), figsize=(2.4 * len(variables), 6),
                              sharey=True)
    axs = np.atleast_1d(axs)

    for name, group in df.groupby(by):
        colour = (colors or {}).get(name)
        for ax, variable in zip(axs, variables):
            ax.plot(group[variable], group[depth], label=str(name), color=colour)
    for ax, variable in zip(axs, variables):
        ax.set_xlabel(variable)
    axs[0].set_ylabel(f"{depth} (m)")
    axs[0].set_ylim(np.nanmax(df[depth]) * 1.02, 0)
    if legend and df[by].nunique() <= 12:
        axs[-1].legend()
    for i, ax in enumerate(axs):
        ax.text(0.04, 0.97, chr(65 + i), transform=ax.transAxes,
                fontweight="bold", va="top")
    return axs


def plot_ts(df: pd.DataFrame, by: str = "profile", salinity: str = "Salinity",
            temperature: str = "TempCT", ax=None, colors=None, isopycnals: bool = True):
    """A T-S diagram with sigma-0 contours, one line per profile."""
    plt = _style()
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 5))

    if isopycnals:
        try:
            import gsw
            sal = np.linspace(np.nanmin(df[salinity]), np.nanmax(df[salinity]), 60)
            tem = np.linspace(np.nanmin(df[temperature]), np.nanmax(df[temperature]), 60)
            grid_s, grid_t = np.meshgrid(sal, tem)
            sigma = gsw.sigma0(gsw.SA_from_SP(grid_s, 0, -125.1, 48.85), grid_t)
            contours = ax.contour(grid_s, grid_t, sigma, colors="0.7", linewidths=0.6)
            ax.clabel(contours, inline=True, fmt="%.1f")
        except Exception:
            pass

    for name, group in df.groupby(by):
        ax.plot(group[salinity], group[temperature], label=str(name),
                color=(colors or {}).get(name))
    ax.set_xlabel("Practical salinity")
    ax.set_ylabel("Temperature (°C)")
    return ax


__all__ = ["Cast", "read_cnv", "to_house", "house_name", "find_casts", "load_archive",
           "plot_profiles", "plot_ts", "STAGES", "ML_PER_L_TO_UMOL_PER_L"]
