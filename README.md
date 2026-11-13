# Suite RSPMatch — Ground Motion Selection & Spectral Matching

**A complete workflow for selecting seed accelerograms from the ESM database,
computing GMPE target spectra, and performing RSPMatch spectral matching.**

Everything is driven by JSON configuration files, so a run is reproducible
and easy to script.

---

## Code Map

| Script (`src/`) | Role | Command line |
|---|---|---|
| `generate_configs.py` | Build one JSON config per event/GMPE pair from the GMPE selection file | `generate_configs.py [--selection-file F] [--all]` |
| `compute_targetspectra.py` | Compute GMPE target spectra with OpenQuake and write `.tgt` files | `compute_targetspectra.py [--show] <config.json>` |
| `download_seeds.py` | Query ESM, download seed waveforms, rank them against the target | `download_seeds.py <config.json> [--dry-run] [--local] [--plot] [--min-seeds N] [--max-seeds N]` |
| `Matching_handle.py` | Generate RSPMatch inputs, run `rspm09`, trigger plots | `Matching_handle.py <config.json> [runfile\|batch\|rspm\|visualize\|all] [-n N]` |
| `Visualize.py` | Spectral-matching figures (spectra, accelerograms, Stockwell) | `Visualize.py <Input_FNNN> [SUFFIX]` |
| `IM_Analysis_SpectralMatched.py` | Intensity-measure analysis of seed vs. matched motion | `IM_Analysis_SpectralMatched.py <config.json>` |
| `rank_displacement.py` | Rank matched accelerograms by final displacement (baseline QA) | `rank_displacement.py [-c CONFIG] [-n N] [-k Corr\|RUN4] [-m final\|ratio]` |
| `signal_analysis.py` | Library: waveform I/O, filtering, RotD50, response spectra, IMs | imported |
| `gmpe.py` | Library: GMPE evaluation helpers on top of OpenQuake | imported |
| `plot_par.py` | Library: plotting helpers for spectra and IM comparisons | imported |
| `rspm09` | RSPMatch Fortran executable | invoked by `Matching_handle.py` |
| `NotYet/` | Legacy / experimental scripts (GMPE selection GUIs, Windows variants, older copies) | not part of the main pipeline |

---

## Requirements

**Python packages**

```
numpy  scipy  matplotlib  pandas
obspy  stockwell  pyrotd  requests
```

- `pyrotd` provides the C-accelerated RotD50 spectra used by
  `download_seeds.py` and `signal_analysis.py`.
- OpenQuake is only needed for `compute_targetspectra.py`.

**OpenQuake environment**

`compute_targetspectra.py` expects the OpenQuake environment at
`~/openquake/bin/python`. If launched with a different interpreter it
re-executes itself with that one automatically.

**ESM access**

`download_seeds.py` talks to `https://esm-db.eu`. The token is read from
`~/.esmtoken` when the file exists; `--token-file` overrides the path.

**RSPMatch**

The Fortran binary `rspm09` must be executable. A copy lives in both `src/`
and `Exemple/`.

> On this machine the analysis scripts are normally run with the Anaconda
> base interpreter (`/Users/fiorella/anaconda3/bin/python`), which provides
> `obspy`, `stockwell` and `pyrotd`.

---

## Workflow Overview

```mermaid
flowchart TD
    A["GMPE selection<br/>first_test_selection.json"] --> B["generate_configs.py<br/>configs/config_{event}_{GMPE}.json"]
    B --> C["compute_targetspectra.py<br/>Input{SUFFIX}/target{SUFFIX}.tgt"]
    C --> D["download_seeds.py<br/>Input{SUFFIX}/file*.acc"]
    D --> E["Matching_handle.py all<br/>Input{SUFFIX}/RUN*.inp"]
    E --> F["rspm09<br/>Output{SUFFIX}/RUN*.acc/.rsp/.unm"]
    F --> G["Visualize.py<br/>Figures{SUFFIX}/Input_F*.pdf"]
    F --> H["IM_Analysis_SpectralMatched.py<br/>Figures{SUFFIX}/FIG_IM_*.pdf"]
    F --> I["rank_displacement.py<br/>Figures_DISP/{kind}/"]
```

`{SUFFIX}` is read from the config, e.g. `_first_test_Ak2014`.

---

## Quick Start

```bash
cd Exemple/

# 1. Config files from the GMPE selection
python ../src/generate_configs.py

# 2. GMPE target spectrum
python ../src/compute_targetspectra.py configs/config_first_test_Ak2014.json

# 3. Download and rank seed waveforms from ESM
python ../src/download_seeds.py configs/config_first_test_Ak2014.json

# 4. Full spectral matching (runfile → batch → rspm09 → visualize)
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all

# 5. Intensity measures
python ../src/IM_Analysis_SpectralMatched.py configs/config_first_test_Ak2014.json

# 6. Optional: rank matched signals by residual displacement
python ../src/rank_displacement.py -c configs/config_first_test_Ak2014.json
```

All commands must be run **from `Exemple/`**: the scripts resolve `configs/`,
`Input{SUFFIX}/`, `Output{SUFFIX}/`, `Seed/` and `Figures*` relative to the
current directory.

---

## Step by Step

### 1. Config generation — `generate_configs.py`

Reads the selection file (default `first_test_selection.json`, a mapping
`event → [[gmpe_name, gmpe_code], …]`) and writes
`configs/config_{event}_{gmpe_code}.json`. The events to process are listed
in the `EVENTS` constant at the top of the script.

```bash
python ../src/generate_configs.py
python ../src/generate_configs.py --selection-file my_list.json
python ../src/generate_configs.py --all     # one aggregate config, all selected GMPEs
```

The base RSPMatch parameters (`FIXED_HEADER`), the per-RUN settings
(`RUN_CONFIG`) and the scenario (`SCENARIO`) are constants in the script;
edit them there before generating configs.

### 2. Target spectrum — `compute_targetspectra.py`

```bash
python ../src/compute_targetspectra.py configs/config_first_test_Ak2014.json
python ../src/compute_targetspectra.py --show configs/config_first_test_Ak2014.json
```

For every GMPE listed in the config it writes
`Input{SUFFIX}/target{SUFFIX}.tgt` (frequency, 5 %-damped PSA) and a summary
figure `Figures/Alea_{events}events.pdf`. `--show` leaves the figure open.

### 3. Seed selection — `download_seeds.py`

```bash
python ../src/download_seeds.py configs/config_first_test_Ak2014.json
python ../src/download_seeds.py configs/config_first_test_Ak2014.json --dry-run
python ../src/download_seeds.py configs/config_first_test_Ak2014.json --local
python ../src/download_seeds.py configs/config_first_test_Ak2014.json --plot
python ../src/download_seeds.py configs/config_first_test_Ak2014.json --min-seeds 30 --max-seeds 60
```

| Option | Effect |
|---|---|
| `--dry-run` | Query ESM and print the selection, download nothing |
| `--local` | Use existing `Input{SUFFIX}/file*.acc` files instead of querying ESM |
| `--plot` | Also produce the RotD50 vs. target comparison figure |
| `--min-seeds N` / `--max-seeds N` | Counts of **waveform files** (two components per station pair) |
| `--token-file F` | ESM token path (default `~/.esmtoken`) |

Selection logic (see the script docstring for the full specification):

1. Scenario filters from `SCENARIO`: magnitude, depth, epicentral distance,
   Vs30, and rake-derived style of faulting.
2. ESM query restricted to `BEST,GOOD` records, manually processed (`MP`),
   plus a client-side hypocentral-distance filter.
3. Progressive broadening if fewer than `min_seeds` files are found
   (Vs30 ±200 → ±500 → none; hypocentral tolerance 10 → 20 → 30 km;
   magnitude ±0.5 → ±1.0). An extreme ±2.0 tier is used only when fewer
   than 10 waveforms are retrieved.
4. Candidates sorted by magnitude–distance proximity, then capped to
   `max_seeds / 2` station pairs.
5. Horizontal components only (HNN/HNE); RotD50 compared to the target with
   a weighted MSPE (weight 3 in the 1–10 Hz band).
6. Amplitude scaling of each component (`α = mean(target)/mean(RotD50)`) and
   save of the best pairs.

Outputs:

- `Input{SUFFIX}/file{NNN}_{STATION}_HNN.acc` and `…_HNE.acc` — inputs for
  `rspm09`.
- `Seed/{scenario}_{gmpe}/` — original DYNA archive, per-station RotD50
  spectra and ranking metadata.

### 4. Spectral matching — `Matching_handle.py`

```bash
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json runfile
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json batch
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json rspm
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json visualize
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all -n 5
```

| Mode | Action |
|---|---|
| `runfile` (default) | Write `Input{SUFFIX}/RUN{1..N}{SUFFIX}_F{NNN}.inp` |
| `batch` | Write the `Input_F{NNN}` batch files consumed by `rspm09` |
| `rspm` | Launch `rspm09` for every batch file |
| `visualize` | Run `Visualize.py` for every batch file |
| `all` | `runfile` → `batch` → `rspm` → `visualize`, file by file |
| `-n N` / `--num-files N` | Process only `F001…FN`, overriding `NUM_FILES` |

Each RUN applies a different matching setup from `RUN_CONFIG` (iterations,
scale flag, tolerance, frequency band). RUN1 starts from the seed; RUN2–RUN4
chain from the result of the previous run.

Outputs: `Output{SUFFIX}/RUN{run}{SUFFIX}_F{NNN}.acc`, `.rsp`, `.unm`, plus
the `Corr_RUN4…acc` corrected files and
`Figures{SUFFIX}/Input_F{NNN}{SUFFIX}.pdf`.

### 5. Intensity measures — `IM_Analysis_SpectralMatched.py`

```bash
python ../src/IM_Analysis_SpectralMatched.py configs/config_first_test_Ak2014.json
```

Compares seed and RUN4-matched motion over a broad IM set (PGA/PGV/PGD,
Arias intensity, significant duration, cumulative absolute velocity, Housner
intensity, spectral intensities, …) using `signal_analysis.mytools`, and
plots the values against empirical predictions.

Outputs, per processed file, in `Figures{SUFFIX}/`:

- `FIG_IM_{RUN}_{SUFFIX}_F{NNN}.pdf`
- `Tmatch_{RUN}_{SUFFIX}_F{NNN}.pdf`
- `TmatchRAW_{RUN}_{SUFFIX}_F{NNN}.pdf`

### 6. Displacement ranking — `rank_displacement.py`

```bash
python ../src/rank_displacement.py -c configs/config_first_test_Ak2014.json
python ../src/rank_displacement.py                      # scan every Output_* folder
python ../src/rank_displacement.py -s Ak2014 --top 10
python ../src/rank_displacement.py -n 10 -m ratio
python ../src/rank_displacement.py -f "Output_*/*.acc" --no-show
```

Ranks matched accelerograms by how far the final displacement is from zero
(double integration of acceleration). The default metric is `|d_end|`;
`ratio` uses `|d_end| / max|D|`.

| Option | Effect |
|---|---|
| `-c`, `--config` | Read `SUFFIX`/`BASE_DIR`/`TARGET_FILE` from a project config (repeatable) |
| `-k`, `--kind` | `Corr` (default, `Corr_RUN4*.acc`) or `RUN4` (`RUN4*.acc`) |
| `-n`, `--num-files` | Rank only `F001…FN`; by default every `.acc` found |
| `-s`, `--suffix` | Keep only `Output_*` folders whose suffix contains the text |
| `-f`, `--files` | Explicit glob(s) of `.acc` files |
| `-m`, `--metric` | `final` (default) or `ratio` |
| `--top N` | Plot only the N best signals per folder |
| `-o`, `--outdir` | Output directory (default `Figures_DISP/{kind}`) |
| `--no-show` | Save figures without opening them |

Outputs: per-folder ranking PDF, summary PDF, and
`Figures_DISP/{kind}/displacement_ranking_{kind}.csv`.

---

## Config File Anatomy

```jsonc
{
  "SUFFIX":     "_first_test_Ak2014",              // drives every folder/file name
  "NUM_FILES":  10,                                // accelerograms per run
  "NUM_RUNS":   4,                                 // chained RSPMatch runs
  "TARGET_FILE": "target_first_test_Ak2014.tgt",   // inside Input{SUFFIX}/
  "RUN_CONFIG": {                                  // per-run matching settings
    "1": { "iterations": 20, "scale_factor": 1, "tolerance_default": 0.05,
           "tolerance_f001": 0.15, "scale_flag": "2  0.",
           "freq_match": "1.0  33.", "use_target": true },
    "2": { "...": "..." }
  },
  "FIXED_HEADER": {                                // rspm09 header, same every run
    "model": 7, "convergence_damping": 1.0, "group_size": 30,
    "interpolate": 1, "min_eigenvalue": "1.0e-04", "max_freq": 50.0,
    "fband": "0.0 0.0 4", "mod_pga": 0, "randomize": "0  0.0", "baseline": 0
  },
  "SCENARIO": {
    "events": {
      "first_test": { "Epi": 10, "depth": 12, "mag": 5.6,
                      "depthBT": 10, "magBT": 5.6,
                      "GMPElist": ["AkkarEtAlRhyp2014"],
                      "GMPE_CODE": "Ak2014" }
    },
    "Vs30": 1000, "rake": 90, "dip": 30, "Rx": -1, "Ry0": 0
  }
}
```

- `TARGET_FILE` is optional (defaults to `target{SUFFIX}.tgt`).
- `BASE_DIR` is optional and defaults to `.`.
- `RUN_CONFIG` string keys are converted to integers on load.

---

## Output Naming

| Prefix | Produced by | Contents |
|---|---|---|
| `Input{SUFFIX}/` | target + seeds | `target*.tgt`, `file*.acc`, `RUN*.inp` |
| `Input_F{NNN}` | `Matching_handle.py batch` | batch file read by `rspm09` |
| `Output{SUFFIX}/` | `rspm09` / `Matching_handle.py` | `RUN*_F*.acc/.rsp/.unm`, `Corr_RUN4*` |
| `Seed/{scenario}_{gmpe}/` | `download_seeds.py` | DYNA archive, RotD50 spectra, ranking |
| `Figures/` | `compute_targetspectra.py` | `Alea_*events.pdf` |
| `Figures{SUFFIX}/` | `Visualize.py`, IM analysis | `Input_F*.pdf`, `FIG_IM_*`, `Tmatch_*` |
| `Figures_DISP/{kind}/` | `rank_displacement.py` | ranking PDFs + CSV |

---

## Documentation — Man Pages

Detailed documentation for each component is in the [`Man/`](./Man/) directory:

| Component | Script | Man page |
|-----------|--------|----------|
| Config generator | `generate_configs.py` | [`Man/README_generate_configs.md`](./Man/README_generate_configs.md) |
| Target spectrum | `compute_targetspectra.py` | [`Man/README_compute_targetspectra.md`](./Man/README_compute_targetspectra.md) |
| Seed selection | `download_seeds.py` | [`Man/README_download_seeds.md`](./Man/README_download_seeds.md) |
| Spectral matching | `Matching_handle.py` | [`Man/README_Matching_handle.md`](./Man/README_Matching_handle.md) |
| Visualisation | `Visualize.py` | [`Man/README_Visualize.md`](./Man/README_Visualize.md) |
| IM analysis | `IM_Analysis_SpectralMatched.py` | [`Man/README_IM_Analysis_SpectralMatched.md`](./Man/README_IM_Analysis_SpectralMatched.md) |

Displacement ranking is documented in the script docstring and in
[Step by Step](#6-displacement-ranking--rank_displacementpy) below. Some Man
pages still show older paths under `src/NotYet/`; the scripts now live
directly in `src/`.

---

## Repository Structure

```
Suite_RSPMatch/
├── README.md
├── LICENSE
│
├── Man/                                  ← component documentation
│   ├── README_generate_configs.md
│   ├── README_compute_targetspectra.md
│   ├── README_download_seeds.md
│   ├── README_Matching_handle.md
│   ├── README_Visualize.md
│   └── README_IM_Analysis_SpectralMatched.md
│
├── Exemple/                              ← working directory
│   ├── configs/                          ← generated JSON configs
│   ├── first_test_selection.json         ← GMPE selection
│   ├── gmpe_catalogue.csv                ← GMPE catalogue
│   ├── Input_first_test_Ak2014/          ← target + seed accelerograms
│   ├── Input_F001 … Input_F010            ← rspm09 batch files
│   ├── Output_first_test_Ak2014/         ← matched .acc/.rsp/.unm
│   ├── Seed/                             ← ESM archive + RotD50 analysis
│   ├── Figures/                          ← target spectra plots
│   ├── Figures_first_test_Ak2014/        ← matching + IM figures
│   ├── Figures_DISP/                     ← displacement rankings
│   └── rspm09                            ← RSPMatch executable
│
└── src/                                  ← source code
    ├── generate_configs.py               ← selection → configs
    ├── compute_targetspectra.py          ← GMPE target spectra (OpenQuake)
    ├── download_seeds.py                 ← ESM search + seed selection
    ├── Matching_handle.py                ← RSPMatch workflow manager
    ├── Visualize.py                      ← matching figures
    ├── IM_Analysis_SpectralMatched.py    ← intensity-measure analysis
    ├── rank_displacement.py              ← displacement ranking / QA
    ├── signal_analysis.py                ← waveform & IM library
    ├── gmpe.py                           ← GMPE evaluation helpers
    ├── plot_par.py                       ← plotting helpers
    ├── rspm09                            ← RSPMatch executable
    └── NotYet/                           ← legacy / experimental
        ├── GMPE_selection.py
        ├── gmpe_selection_gui*.py
        ├── generate_configs_gui.py
        ├── compute_target_win.py
        ├── check_set.py
        ├── list_gmpe_params.py
        ├── parametri_matched_Baseline.py
        └── … older copies of the main scripts
```

---

## External Dependencies

| Resource | Purpose |
|----------|---------|
| [OpenQuake Engine](https://github.com/gem/oq-engine) | GMPE computation (`compute_targetspectra.py`) |
| [pyrotd](https://github.com/arkottke/pyrotd) | C-accelerated RotD50 response spectra |
| [Obspy](https://github.com/obspy/obspy) | Signal processing (taper, band-pass) |
| [Stockwell](https://github.com/claudiodsf/stockwell) | S-transform for time-frequency plots |
| [GMPE_Selection](https://github.com/fiorellalan/GMPE_Selection) | Graphical tool to create the GMPE selection file |
| [RSPMatch21](https://github.com/abrahamson/RSPMatch21) | Fortran spectral-matching engine (`rspm09`) |
| [Seismic-Intensity-Measure](https://github.com/fiorellalan/Seismic-Intensity-Measure) | Underlying IM computation library |
| [ESM Database](https://esm-db.eu/) | European Strong-Motion waveform archive |

---

## Licence

GNU General Public License v3 — see [`LICENSE`](./LICENSE).
Copyright (C) 2010-2022 Maria LANCIERI.
