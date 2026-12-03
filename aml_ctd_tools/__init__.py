"""AML-CTD-Tools: read, trim and convert CTD casts (AML-6, IOS Header, Sea-Bird .cnv).

The readers live in :mod:`aml_ctd_tools.ctd_readers`; the Sea-Bird ``.cnv`` reader in
:mod:`aml_ctd_tools.seabird`; smoothing, binning and date checks in
:mod:`aml_ctd_tools.processing`; the AML-6 WiFi/SFTP helpers in :mod:`aml_ctd_tools.download`.
The most-used functions are re-exported here::

    from aml_ctd_tools import read_cast, load_casts
"""
from . import ctd_readers, processing, seabird
from .ctd_readers import (
    DEFAULT_GLOBS,
    UMOL_PER_ML_O2,
    add_teos10,
    cast_time,
    find_casts,
    load_casts,
    read_aml,
    read_cast,
    read_cnv,
    read_ios,
    sniff_format,
    trim_downcast,
)
from .processing import bin_casts, normalise_date, smooth

__version__ = "0.2.0"

__all__ = [
    "ctd_readers", "processing", "seabird", "DEFAULT_GLOBS", "UMOL_PER_ML_O2", "add_teos10",
    "bin_casts", "cast_time", "find_casts", "load_casts", "normalise_date", "read_aml",
    "read_cast", "read_cnv", "read_ios", "smooth", "sniff_format", "trim_downcast",
    "__version__",
]
