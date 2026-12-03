# AML-CTD-Tools

Jupyter notebooks for downloading, processing, and visualising CTD cast data collected with an **AML-6 CTD** in Barkley Sound (Bamfield Marine Sciences Centre, British Columbia).  
Developed for use in **EOSC 473/573** (Methods in Oceanography, University of British Columbia).

---

## Notebooks

| Notebook | Purpose |
|----------|---------|
| [`CTD_Data_Download.ipynb`](CTD_Data_Download.ipynb) | Download raw cast files from the AML-6 over its onboard WiFi network |
| [`CTD_Data_Extraction.ipynb`](CTD_Data_Extraction.ipynb) | Load, trim, and visualise casts — station map via **cartopy** |
| [`CTD_Data_Extraction_mmap.ipynb`](CTD_Data_Extraction_mmap.ipynb) | Same as above with station map via **py_m_map** (a Python port of M-Map which produces excellent oceanographic maps) |
| [`CTD_Data_Extraction_Batch.ipynb`](CTD_Data_Extraction_Batch.ipynb) | Batch-process all cast files and export one CSV per day (optionally depth-binned) |

Casts are read by the `aml_ctd_tools` package ([`aml_ctd_tools/ctd_readers.py`](aml_ctd_tools/ctd_readers.py)): AML `.aml`, IOS Header (`.ctd`, `.ctd.txt`) and processed Sea-Bird `.cnv` (via [`aml_ctd_tools/seabird.py`](aml_ctd_tools/seabird.py)). The notebooks import it straight from this folder, so it need not be installed to use them; install it with pip (below) to use the readers from anywhere else.

---

## Quickstart

### 1 · Download cast files

Open `CTD_Data_Download.ipynb` on a laptop, not JupyterHub: it uses the laptop's WiFi to reach the CTD. Set `PLATFORM = 'mac'` or `PLATFORM = 'windows'` at the top of the configuration cell, then run all cells. The notebook will:

1. Connect to the AML-6 WiFi network (`AML_A60178`).
2. List available cast files on the instrument.
3. Download new files to `~/Documents/CTD Data/<YYYY-MM-DD>/`.
4. Sort casts chronologically and flag incomplete files.

### 2 · Process and visualise

Open `CTD_Data_Extraction.ipynb` (or the `_mmap` variant). Set `DATE_PATTERNS` in the **USER CONFIGURATION** cell to match the date(s) of your casts, then run all cells (`Kernel → Restart & Run All`). Dates are zero-padded automatically, so `2026-11-4` is read as `2026-11-04`. Optional settings in the same cell:

- `EXCLUDED_PROFILES` — casts to leave out of the map and plots
- `BIN_DATA` / `BIN_COORD` / `BIN_SIZE` — average each cast into depth (m) or pressure (dbar) bins (default 0.5 m) before plotting
- `FILE_GLOBS` / `DATA_DIRS_OVERRIDE` — which files to read, and from which folders instead of `CTD Data/<date>`
- `PROFILE_MAX_DEPTH` — deepest depth on the profile plots (default 30 m; `None` for the whole cast)

The notebook produces:

- Diagnostic trim plot (full record vs. downcast)
- Station map overlaid on multibeam bathymetry
- Multi-panel CTD profiles (the variables each cast has)
- Multi-variable overlay profile
- Dissolved oxygen concentration and percent saturation
- Apparent Oxygen Utilization (AOU)
- Temperature–Salinity (T-S) diagram with isopycnals
- Depth-range summary for a chosen cast and depth window

### 3 · Export to CSV

Open `CTD_Data_Extraction_Batch.ipynb` and run all cells to process every day folder in `CTD Data/` and write one CSV per day (`YYYY-MM-DD_extracted.csv`) into that folder. Set `DATE_FILTER` to process only a month (`'2026-11'`), a day (`'2026-11-04'`) or a list of either; `None` processes everything. Set `BIN_DATA = True` to average each cast into bins instead of smoothing, on depth (`BIN_COORD = 'Depth'`, output `YYYY-MM-DD_extracted_binned0.5m.csv`) or pressure (`BIN_COORD = 'Pressure'`, output `YYYY-MM-DD_extracted_binned0.5dbar.csv`). An `n_samples` column gives the number of readings in each bin.

---

## Installing the readers with pip

The cast readers install as a Python package, `aml-ctd-tools` (imported as `aml_ctd_tools`):

```bash
pip install git+https://github.com/HalBradbury/AML-CTD-Tools.git   # from GitHub
pip install -e .                                                    # from a local clone, editable
pip install -e ".[notebooks]"                                       # plus everything the notebooks use
```

Optional extras: `plot` (matplotlib, for `seabird.plot_profiles` / `plot_ts`), `notebooks` (the notebook dependencies except `py_m_map`) and `download` (`paramiko`, for the Windows download notebook). The package installs only the readers; the notebooks and the bathymetry file stay in the repository.

```python
from aml_ctd_tools import read_cast, trim_downcast, add_teos10

data, meta = read_cast('aml_log_2026-11-04_10-15-00.aml')
data = trim_downcast(data)
data = add_teos10(data, meta['lat'], meta['lon'])
```

---

## Dependencies

Install into a conda environment:

```bash
conda create -n ctd python=3.11
conda activate ctd
conda install -c conda-forge numpy pandas xarray matplotlib cmocean seaborn gsw netcdf4 cartopy jupyter
pip install paramiko   # Windows download notebook only
```

> **py_m_map** — the `_mmap` extraction notebook uses `py_m_map`, a Python port of R. Pawlowicz's MATLAB m_map toolbox. This package is under active development and will be made available as a separate repository soon; installation instructions will be added here when it is released.

---

## Repository layout

```
AML-CTD-Tools/
├── CTD_Data_Download.ipynb           # Cross-platform download
├── CTD_Data_Extraction.ipynb         # Analysis — cartopy maps
├── CTD_Data_Extraction_mmap.ipynb    # Analysis — py_m_map maps
├── CTD_Data_Extraction_Batch.ipynb   # Batch CSV export (optional depth binning)
├── aml_ctd_tools/                    # pip-installable package
│   ├── ctd_readers.py                #   Cast readers: AML, IOS Header, Sea-Bird .cnv
│   ├── seabird.py                    #   Sea-Bird .cnv reader (port of ctd_rd.m)
│   ├── processing.py                 #   Smoothing, binning and date checks
│   └── download.py                   #   AML-6 WiFi/SFTP helpers
├── pyproject.toml                    # Package metadata for pip
├── LICENSE                           # MIT Licence
└── barkley_sound_1_navd88_2016.nc    # Multibeam bathymetry (Barkley Sound, 2016)
```

---

## Data layout

The notebooks expect cast files to be organised as follows (created automatically by the download notebook):

```
~/Documents/CTD Data/
└── YYYY-MM-DD/
    ├── aml_log_YYYY-MM-DD_HH-MM-SS.aml
    └── ...
```

---

## Notes

- The AML-6 records dissolved oxygen in **µmol/L**. The notebooks use this unit by default; set `DO_UNITS = 'mL/L'` in the configuration cell to convert to the legacy mL/L unit (1 mL O₂ = 44.661 µmol).
- TEOS-10 quantities (Absolute Salinity, Conservative Temperature, σ₀) are computed using the [`gsw`](https://teos-10.github.io/GSW-Python/) package.
- On **macOS**, the download notebook uses `/usr/bin/expect` to drive `sftp` interactively. This is required because macOS Local Network privacy restrictions block Python's `socket` module and `nc` from reaching the instrument's local-network IP (172.18.x.x).
- The **browser** you use to run JupyterLab must also have Local Network access enabled. On macOS, go to **System Settings → Privacy & Security → Local Network** and ensure your browser is toggled on. If the toggle is missing, open any notebook cell and run a command — macOS will prompt you to grant access.
- On **Windows**, the download notebook uses `paramiko` for SFTP and `netsh` for WiFi management.

---

## Licence

Released under the [MIT Licence](LICENSE).
