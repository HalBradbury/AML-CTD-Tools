"""Processing helpers shared by the notebooks: date checking, smoothing and binning.

    normalise_date('2026-11-4')               -> '2026-11-04'
    smooth(series, window_s=1, rate_hz=20)    -> centred rolling mean
    bin_casts(frame, bin_size=0.5)            -> one row per (cast, bin)
"""
import re
from datetime import date

import numpy as np


def normalise_date(date_str, allow_month=False):
    """Return a zero-padded 'YYYY-MM-DD' string ('YYYY-MM' too if allow_month).

    Day folders use zero-padded names, so '2026-11-4' would match nothing; this pads it to
    '2026-11-04' (printing a note) and raises ValueError if the date is malformed or invalid.
    """
    s = str(date_str).strip()
    day = r'(?:-(\d{1,2}))?' if allow_month else r'-(\d{1,2})'
    m = re.fullmatch(r'(\d{4})-(\d{1,2})' + day, s)
    form = 'YYYY-MM or YYYY-MM-DD' if allow_month else 'YYYY-MM-DD'
    if m is None:
        raise ValueError(f'Date {date_str!r} must be {form}, e.g. 2026-11-04.')
    y, mo, d = m.groups()
    try:
        date(int(y), int(mo), int(d or 1))
    except ValueError as e:
        raise ValueError(f'Date {date_str!r} is not a valid calendar date ({e}).') from None
    out = f'{y}-{int(mo):02d}' + (f'-{int(d):02d}' if d else '')
    if out != s:
        print(f'Note: date {date_str!r} interpreted as {out!r}.')
    return out


def smooth(series, window_s=1, rate_hz=20):
    """Centred rolling mean over window_s seconds of samples taken at rate_hz.

    center=True keeps features at the right depth instead of shifting them upward;
    min_periods=1 avoids NaN at the top and bottom of a cast. A window of one sample
    or less returns the series unchanged. Apply it to one cast at a time.
    """
    n = int(round(window_s * rate_hz))
    if n > 1:
        return series.rolling(n, center=True, min_periods=1).mean()
    return series.copy()


def bin_casts(frame, bin_size=0.5, coord='Depth', group_col='profile'):
    """Average each cast into bins of `coord` centred on multiples of bin_size.

    Returns one row per (cast, bin): the mean of each numeric column, the first value of
    each text column, the bin centre in `coord`, and 'n_samples'. Pass group_col=None
    for a frame holding a single cast.
    """
    if bin_size <= 0:
        raise ValueError('bin_size must be positive.')
    if coord not in frame.columns:
        raise ValueError(f'Cannot bin on {coord!r}: no such column in the data.')

    keys = [group_col] if group_col else []
    f = frame.dropna(subset=[coord]).copy()
    # floor(x + 0.5) puts values on a bin edge in the deeper bin
    # (Python's round() uses banker's rounding).
    f['_bin'] = np.floor(f[coord] / bin_size + 0.5) * bin_size

    skip = set(keys) | {'_bin', coord}
    num_cols = [c for c in f.select_dtypes('number').columns if c not in skip]
    txt_cols = [c for c in f.columns if c not in num_cols and c not in skip]

    grouped = f.groupby(keys + ['_bin'], sort=True)
    out = grouped[num_cols].mean()
    if txt_cols:
        out = out.join(grouped[txt_cols].first())
    out['n_samples'] = grouped.size()

    out = out.reset_index().rename(columns={'_bin': coord})
    out[coord] = out[coord].round(6)   # remove float noise, e.g. 1.4999999
    return out
