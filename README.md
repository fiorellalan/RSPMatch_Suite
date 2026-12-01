# Suite RSPMatch — Ground-Motion Selection & Spectral Matching

A reproducible, config-driven workflow that turns a **GMPE selection** into
**spectrum-compatible seed accelerograms** and **RSPMatch-matched records**:

> target spectra from OpenQuake GMPEs → seed selection from the ESM database →
> chained spectral matching with `rspm09` → visual QA, intensity measures and
> displacement checks.

Every run is described by a JSON config, so results are reproducible and easy
to script or batch.

| | |
|---|---|
| **Input** | GMPE selection file (`first_test_selection.json`) |
| **Driver** | one JSON config per *event × GMPE* pair |
| **Engine** | `rspm09` — [RSPMatch21](https://github.com/abrahamson/RSPMatch21) (Fortran) |
| **Outputs** | `.tgt`, `.acc`, `.rsp`, `.unm`, PDF/PNG figures, CSV/text reports |
| **Python** | 3.10+ (tested with 3.13 / Anaconda) |
| **Licence** | GPL-3.0 — see [`LICENSE`](./LICENSE) |

## Contents

- [What the suite does](#what-the-suite-does)
- [Code map](#code-map)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Workflow overview](#workflow-overview)
- [Step by step](#step-by-step)
- [Config file anatomy](#config-file-anatomy)
- [Output naming](#output-naming)
- [Documentation — Man pages](#documentation--man-pages)
- [Repository structure](#repository-structure)
- [Troubleshooting](#troubleshooting)
- [Dependencies & references](#dependencies--references)
- [Licence](#licence)

---

## What the suite does

| Capability | Script(s) |
|---|---|
| **Target spectra** — 5 %-damped PSA from any OpenQuake GSIM, clipped to the GSIM native period range and resampled on a 100-point log grid | `compute_targetspectra.py` |
| **Seed selection, record level** — tiered ESM query, RotD50-vs-target ranking, amplitude scaling of the best station pairs | `download_seeds.py` |
| **Seed selection, set level** — chooses *N* spectra whose **scaled mean** matches the target, with a hard ASCE 7-16 / EC8 mean band (disable with `--mean-band none`) | `select_ensemble_seeds.py`, `ensemble_selection.py` |
| **Optional strong-motion trimming** — Arias-window or FilterPicker5 cut + baseline correction before scoring | `download_seeds.py --cut-seed` / `--picker-cut` |
| **Spectral matching** — chained RUN1…RUN*n*, each with its own iterations, scale flag and frequency band | `Matching_handle.py` + `rspm09` |
| **Visual QA** — response spectra, accelerograms, S-transform and difference panels | `Visualize.py` |
| **Intensity measures** — PGA/PGV/PGD, Arias, CAV, Housner, durations vs. empirical models; writes the baseline-corrected `Corr_RUN*` files | `IM_Analysis_SpectralMatched.py` |
| **Displacement check** — ranks records by residual final displacement | `rank_displacement.py` |

---

## Code map

| Script (`src/`) | Role | Entry point |
|---|---|---|
| `generate_configs.py` | Build one JSON config per event/GMPE pair from the selection file | `[--selection-file F] [--all]` |
| `compute_targetspectra.py` | GMPE target spectra via OpenQuake → `.tgt` | `[--show] <config.json>` |
| `download_seeds.py` | ESM query, download, optional strong-motion trimming, record-level ranking | `<config.json>` or `--picker-cut` |
| `select_ensemble_seeds.py` | Set-level (ensemble-mean) selection of *N* spectra | `<config.json> --n-spectra N` |
| `ensemble_selection.py` | Solver library: greedy + 1-swap + ILS, hard mean band | imported |
| `Matching_handle.py` | Writes `.inp` and batch files, runs `rspm09`, triggers plots | `<config.json> <step> [-n N\|all]` |
| `Visualize.py` | 4-page matching figures (spectra, accelerograms, S-transform, differences) | `<Input_FNNN> [SUFFIX]` |
| `IM_Analysis_SpectralMatched.py` | IM comparison seed vs. matched + `Corr_RUN*` files | `<config.json>` |
| `rank_displacement.py` | Rank matched accelerograms by final displacement | `[-c CONFIG] [-k Corr\|RUN4] [-m final\|ratio]` |
| `signal_analysis.py` | Library: waveform I/O, filtering, RotD50, response spectra, IMs | imported |
| `gmpe.py` | Library: GMPE evaluation helpers on top of OpenQuake | imported |
| `plot_par.py` | Library: plotting helpers for spectra and IM comparisons | imported |
| `rspm09` | RSPMatch Fortran executable | invoked by `Matching_handle.py` |

---

## Requirements

**Python 3.10 or newer** — `rank_displacement.py` uses `X | None` annotations
that are evaluated at import time.

| Group | Packages | Needed by |
|---|---|---|
| Core numerics | `numpy`, `scipy` | every script |
| Plotting | `matplotlib` | all figure outputs |
| Waveforms & spectra | `obspy` (taper, band-pass), `stockwell` (S-transform), `pyrotd` (C-accelerated RotD50), `pandas` | `signal_analysis.py` and everything importing it |
| HTTP | `requests` | `download_seeds.py`, `select_ensemble_seeds.py` |
| GMPE engine | [OpenQuake](https://github.com/gem/oq-engine) | `compute_targetspectra.py` only |

```bash
python -m pip install numpy scipy matplotlib pandas obspy stockwell pyrotd requests
```

**OpenQuake environment**

`compute_targetspectra.py` expects the OpenQuake interpreter at
`~/openquake/bin/python`. If launched with any other interpreter it re-executes
itself with that one (`os.execv`), so the process is **replaced**, not nested.

**ESM access**

`download_seeds.py` and `select_ensemble_seeds.py` talk to
`https://esm-db.eu`. The token is read from `~/.esmtoken`; `--token-file`
overrides the path.

**RSPMatch engine**

The Fortran binary `rspm09` must be executable; copies live in `src/` and
`Exemple/`.

**Optional — C picker for `--picker-cut`**

The FilterPicker5 cut windows need the shared library `libpicker.{dylib,so}`,
looked up in `$PICKER_LIB` and then `src/libpicker.*`. It is **not shipped**
in this repository: build it from the Anthony Lomax FilterPicker5 sources
before using that mode. Without it, use `--cut-seed` with the default
`--cut-seed-method arias`.

> On this machine the analysis scripts are normally run with the Anaconda base
> interpreter (`/Users/fiorella/anaconda3/bin/python`), which provides
> `obspy`, `stockwell` and `pyrotd`.

---

## Workflow overview

```mermaid
flowchart TD
    A["GMPE selection<br/>first_test_selection.json"] --> B["generate_configs.py<br/>configs/config_{event}_{GMPE}.json"]
    B --> C["compute_targetspectra.py<br/>Input{SUFFIX}/target{SUFFIX}.tgt"]

    C --> D1["download_seeds.py<br/>record-level ranking"]
    C --> D2["select_ensemble_seeds.py<br/>set-level selection"]

    D1 --> D1o["Input{SUFFIX}/file*.acc<br/>Seed/{scenario}_{GMPE}/"]
    D2 --> D2o["Ensemble{SUFFIX}/<br/>acc/, rot50/, reports"]

    D1o --> E["Matching_handle.py all<br/>Input{SUFFIX}/RUN*.inp + Input_F*.inp"]
    E --> F["rspm09<br/>Output{SUFFIX}/RUN*.acc/.rsp/.unm"]
    F --> G["Visualize.py<br/>Figures{SUFFIX}/Input_F*.pdf"]
    F --> H["IM_Analysis_SpectralMatched.py<br/>FIG_IM_*, Tmatch_*, Corr_RUN*.acc"]
    F --> I["rank_displacement.py<br/>Figures_DISP/{kind}/"]
```

`{SUFFIX}` is read from the config, e.g. `_first_test_Ak2014`. The two
selection branches are **alternatives** (record-level or set-level); the
ensemble output is standalone and can be fed to `rspm09` after renaming
`ens{NNN}_*.acc` → `file{NNN}_*.acc` in `Input{SUFFIX}/`.

---

## Quick start

```bash
cd Exemple/

# 1. Config files from the GMPE selection
python ../src/generate_configs.py

# 2. GMPE target spectrum
python ../src/compute_targetspectra.py configs/config_first_test_Ak2014.json

# 3. Download and rank seed waveforms from ESM (record level)
python ../src/download_seeds.py configs/config_first_test_Ak2014.json

# 4. Full spectral matching (runfile → batch → rspm09 → visualize)
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all

# 5. Intensity measures (+ Corr_RUN4 baseline-corrected files)
python ../src/IM_Analysis_SpectralMatched.py configs/config_first_test_Ak2014.json

# 6. Optional: rank matched signals by residual displacement
python ../src/rank_displacement.py -c configs/config_first_test_Ak2014.json

# 7. Optional (alternative to step 3): set-level selection of N spectra
python ../src/select_ensemble_seeds.py configs/config_first_test_Ak2014.json --n-spectra 30
```

All commands must be run **from `Exemple/`**: the scripts resolve `configs/`,
`Input{SUFFIX}/`, `Output{SUFFIX}/`, `Seed/`, `Ensemble{SUFFIX}/` and
`Figures*` relative to the current directory.

Use an interpreter that has `obspy`, `stockwell` and `pyrotd` installed
(e.g. `python3.13` from Anaconda). `compute_targetspectra.py` re-launches itself
with `~/openquake/bin/python`, so it works from any environment.

**Batch over every generated config**

```bash
for cfg in configs/config_*.json; do
  python ../src/compute_targetspectra.py "$cfg"
  python ../src/download_seeds.py "$cfg"
  python ../src/Matching_handle.py "$cfg" all
done
```

---

## Step by step

### 1. Config generation — `generate_configs.py`

Reads the selection file (default `first_test_selection.json`, a mapping
`event → [[gmpe_code, gmpe_name], …]`, e.g. `["Ak2014", "AkkarEtAlRhyp2014"]`)
and writes `configs/config_{event}_{gmpe_code}.json`. The events to process are
listed in the `EVENTS` constant at the top of the script (default
`["first_test"]`).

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

Core options:

| Option | Effect |
|---|---|
| `--dry-run` | Query ESM and print the selection; download nothing |
| `--local` | Re-use existing `Input{SUFFIX}/file*.acc` instead of querying ESM |
| `--plot` | Also produce the RotD50 vs. target comparison figure |
| `--min-seeds N` / `--max-seeds N` | Bounds on **waveform files** (2 files per station pair); defaults 50 / 60 |
| `--max-per-event N` | Diversity cap: station records per event (default 3 → 6 files); dropped when the magnitude tier is widened |
| `--strict-mw` | Also enforce the tier magnitude window on the `mw` column (ESM filters on its *preferred* magnitude) |
| `--style-of-faulting CODES` | Opt-in ESM focal-mechanism filter: `SS`, `NF`, `TF`, a combination (`SS,NF`) or `auto` (from the config rake). **Default: off** |
| `--token-file F` | ESM token path (default `~/.esmtoken`) |

Optional strong-motion trimming, applied **before** the RotD50 scoring and
before the `.acc` files are written:

| Option | Effect |
|---|---|
| `--cut-seed` | Trim to the strong-motion window and baseline-correct |
| `--arias-low` / `--arias-high` | Arias-intensity bounds in % of the final value (default 0.1 / 99) |
| `--cut-margin-pre` / `--cut-margin-post` | Margins before/after the window in s (default 6 / 3); `--cut-margin` sets both |
| `--cut-seed-method {arias,picker}` | Window source: Arias bounds (default) or FilterPicker5 picks |

Standalone picker mode — no config, no network, reads `Seed/*/*.ASC`:

| Option | Effect |
|---|---|
| `--picker-cut` | Pick each horizontal component, write cut `.acc` + figures + `picker_cut_windows.csv` |
| `--seed-root DIR` | Root holding the tier folders (default `Seed`, falling back to `../Seed`) |
| `--picker-lib PATH` | Path to `libpicker.*` (default `$PICKER_LIB`, then `src/libpicker.*`) |
| `--pick-pre` / `--pick-post` | Seconds kept before the earliest / after the latest pick (default 5 / 5) |
| `--pick-min-duration` | Minimum window length in s (default 10) |
| `--pick-threshold1` / `--pick-threshold2` | FilterPicker5 detection thresholds (default 10) |
| `--pick-filter-window`, `--pick-long-term-window`, `--pick-tupevt` | FilterPicker5 timing parameters (defaults derived from `dt`) |
| `--pick-fallback {arias,whole,skip}` | Rule for components with no pick (default `arias`) |
| `--pick-limit N` | Process at most N NS/EW pairs per tier (`0` = all) |
| `--no-picker-figures` | Skip the per-pair acc/vel/disp figures |

Selection logic (see the script docstring for the full specification):

1. Scenario filters from `SCENARIO`: magnitude, depth, epicentral distance,
   Vs30, and (opt-in) rake-derived style of faulting.
2. ESM query restricted to `BEST,GOOD` records, manually processed (`MP`),
   plus a client-side hypocentral-distance filter.
3. Progressive broadening if fewer than `min_seeds` files are found
   (Vs30 ±200 → ±500 → none; hypocentral tolerance 10 → 20 → 30 km;
   magnitude ±0.5 → ±1.0). The extreme ±2.0 tier is used **only** when fewer
   than 10 waveforms are retrieved.
4. Candidates sorted by magnitude–distance proximity
   (`|ΔM| + |ΔR_hyp|/50`), subject to the per-event cap, then capped to
   `max_seeds / 2` station pairs.
5. Horizontal components only (HNN/HNE); RotD50 compared to the target with
   an amplitude-matched, weighted MSPE (weight 3 in the 1–10 Hz band).
6. Amplitude scaling of each component (`α = mean(target)/mean(RotD50)`) and
   save of the best pairs.

Outputs:

- `Input{SUFFIX}/file{NNN}_{STATION}_HNN.acc` and `…_HNE.acc` — inputs for
  `rspm09`.
- `Seed/{scenario}/` — original DYNA archive (local cache for re-runs).
- `Seed/{scenario}_{gmpe}/` — per-station RotD50 spectra, `seeds_metadata.csv`,
  `seeds_comparison.txt`, `tier_search_history.csv`, reports and PDFs.
- `Figures{SUFFIX}/SeedCut/` — before/after figures when `--cut-seed` is used.
- `Seed/PickerCut/` — cut windows and `picker_cut_windows.csv` in picker mode.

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
| `-n all` / `--all` | Process **every** `file*.acc` found in `Input{SUFFIX}/` (mutually exclusive with `-n N`) |

Each RUN applies a different matching setup from `RUN_CONFIG` (iterations,
scale flag, tolerance, frequency band). RUN1 starts from the seed; RUN2–RUN4
chain from the result of the previous run.

Outputs: `Output{SUFFIX}/RUN{run}{SUFFIX}_F{NNN}.acc`, `.rsp`, `.unm`, and
`Figures{SUFFIX}/Input_F{NNN}{SUFFIX}.pdf`. The baseline-corrected
`Corr_RUN{n}{SUFFIX}_F{NNN}.acc` files are written later by
`IM_Analysis_SpectralMatched.py`, not by this step.

### 5. Intensity measures — `IM_Analysis_SpectralMatched.py`

```bash
python ../src/IM_Analysis_SpectralMatched.py configs/config_first_test_Ak2014.json
```

Compares seed and RUN4-matched motion over a broad IM set (PGA/PGV/PGD,
Arias intensity, significant duration, cumulative absolute velocity, Housner
intensity, spectral intensities, …) using `signal_analysis.mytools`, and
plots the values against empirical predictions.

This is also the step that **baseline-corrects the matched records** and
writes `Output{SUFFIX}/Corr_RUN{N}{SUFFIX}_F{NNN}.acc` (i.e. the files used by
`rank_displacement.py -k Corr`).

Outputs, per processed file:

- `Figures{SUFFIX}/FIG_IM_{RUN}_{SUFFIX}_F{NNN}.pdf`
- `Figures{SUFFIX}/Tmatch_{RUN}_{SUFFIX}_F{NNN}.pdf`
- `Figures{SUFFIX}/TmatchRAW_{RUN}_{SUFFIX}_F{NNN}.pdf`
- `Output{SUFFIX}/Corr_{RUN}{SUFFIX}_F{NNN}.acc`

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

### 7. Set-level selection — `select_ensemble_seeds.py` (optional, alternative to step 3)

Ranking each record against the target does not guarantee that the **mean** of
the selected set matches it: the mean is a property of the ensemble. This tool
solves the set-level problem explicitly, re-using the *same* ESM query,
DYNA parsing and RotD50 code as `download_seeds.py` (imported read-only).

It chooses *N* spectra and per-record factors $s_i$ minimising the weighted
MSE of the scaled ensemble mean:

$$J(s,\mathcal{S}) = \sum_k w_k \left( \frac{\frac{1}{N}\sum_{i \in \mathcal{S}} s_i S_i(T_k)}{S_T(T_k)} - 1 \right)^2$$

with $\mathcal{S}$ the selected set, $S_T$ the target and $w_k$ the same
frequency weights used elsewhere. The solver (in `ensemble_selection.py`)
combines a quadratic expansion of $J$, a greedy forward build, exact 1-swap
local search and projected coordinate descent on the scale factors.

```bash
python ../src/select_ensemble_seeds.py configs/config_first_test_Ak2014.json --n-spectra 30
python ../src/select_ensemble_seeds.py configs/config_first_test_Ak2014.json --n-spectra 20 --mean-band 0.05
python ../src/select_ensemble_seeds.py configs/config_first_test_Ak2014.json --n-spectra 10 --no-download
python ../src/select_ensemble_seeds.py configs/config_first_test_Ak2014.json --n-spectra 10 --dry-run
```

| Option | Effect |
|---|---|
| `--n-spectra N` | Number of spectra (= station pairs = 2 `.acc` files); default 30, ≥30 recommended for the code band |
| `--scale-mode` | `alpha` (default, exactly the `download_seeds.py` scaling), `alpha+ensemble`, `ensemble` |
| `--min-scale` / `--max-scale` | Bounds of the ensemble factor (default 1.0 / 4.0; > 6.0 needs `--force-scale`) |
| `--pool-size M` | Candidate pairs entering the search (default `0` = auto `max(2N, 40)`) |
| `--mean-band R` | **Hard** band `mean/target ∈ [1−R, 1+R]` at every frequency (default 0.10, i.e. ASCE 7-16 / EC8 style; `none` disables) |
| `--mean-lower` / `--mean-upper` | Per-side hard bounds, overriding the band on that side |
| `--mean-tol` | Tolerance used in the reported mean-vs-target checks (default 0.10) |
| `--no-download` | Never query ESM: use only the `Seed/{scenario}/` cache |
| `--dry-run` | Search and rank only — no download, no output files |
| `--outdir DIR` | Output directory (default `Ensemble{SUFFIX}/`) |
| `--seed` | Random seed for the solver (default 0) |

The mean band is enforced with an active-set quadratic penalty; when the pool
or scale range cannot satisfy it, the report states `⚠ NOT satisfied` together
with the residual violation instead of silently returning a non-compliant set.

Outputs in `Ensemble{SUFFIX}/`:

| Path | Contents |
|---|---|
| `acc/ens{NNN}_{STATION}_{HNN,HNE}.acc` | Selected waveforms, scaled by the factor actually applied |
| `rot50/rot50_{STATION}.tgt` | Per-record RotD50 spectrum (unscaled) |
| `seeds_ensemble.csv` | One row per selected spectrum (α, ensemble factor, total factor, files) |
| `ensemble_report.txt` | Scales, mean/target, σ_ln, code-check verdict, search log |
| `mean_target.csv` | Mean spectrum and mean/target at every frequency |
| `ensemble_mean.png` | Target, scaled spectra and their mean |
| `rotd50_cache.npz` | RotD50 cache, speeds up re-runs on the same pool |

The ensemble folder is **standalone**. To run RSPMatch on it, copy
`acc/ens{NNN}_*.acc` into `Input{SUFFIX}/` renamed as `file{NNN}_*.acc`
(`Matching_handle.py` only discovers `file*.acc`).

---

## Config file anatomy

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

## Output naming

| Prefix | Produced by | Contents |
|---|---|---|
| `configs/config_{event}_{GMPE}.json` | `generate_configs.py` | run configuration |
| `Input{SUFFIX}/` | target + seeds | `target*.tgt`, `file*.acc`, `RUN*.inp` |
| `Input_F{NNN}` | `Matching_handle.py batch` | batch file read by `rspm09` |
| `Output{SUFFIX}/` | `rspm09` | `RUN*_F*.acc/.rsp/.unm` |
| `Output{SUFFIX}/Corr_*` | `IM_Analysis_SpectralMatched.py` | baseline-corrected matched accelerograms |
| `Seed/{scenario}/` | `download_seeds.py` | original DYNA archive (cache) |
| `Seed/{scenario}_{gmpe}/` | `download_seeds.py` | RotD50 spectra, metadata, tier history, reports |
| `Seed/PickerCut/` | `download_seeds.py --picker-cut` | cut windows per tier + combined CSV |
| `Ensemble{SUFFIX}/` | `select_ensemble_seeds.py` | `acc/`, `rot50/`, `seeds_ensemble.csv`, report, mean figure, cache |
| `Figures/` | `compute_targetspectra.py` | `Alea_*events.pdf` |
| `Figures{SUFFIX}/` | `Visualize.py`, IM analysis | `Input_F*.pdf`, `FIG_IM_*`, `Tmatch_*` |
| `Figures{SUFFIX}/SeedCut/` | `download_seeds.py --cut-seed` | per-pair before/after cut figures |
| `Figures_DISP/{kind}/` | `rank_displacement.py` | ranking PDFs + CSV |

---

## Documentation — Man pages

Detailed documentation for each component is in the [`Man/`](./Man/) directory:

| Component | Script | Man page |
|-----------|--------|----------|
| Config generator | `generate_configs.py` | [`Man/README_generate_configs.md`](./Man/README_generate_configs.md) |
| Target spectrum | `compute_targetspectra.py` | [`Man/README_compute_targetspectra.md`](./Man/README_compute_targetspectra.md) |
| Seed selection | `download_seeds.py` | [`Man/README_download_seeds.md`](./Man/README_download_seeds.md) |
| Spectral matching | `Matching_handle.py` | [`Man/README_Matching_handle.md`](./Man/README_Matching_handle.md) |
| Visualisation | `Visualize.py` | [`Man/README_Visualize.md`](./Man/README_Visualize.md) |
| IM analysis | `IM_Analysis_SpectralMatched.py` | [`Man/README_IM_Analysis_SpectralMatched.md`](./Man/README_IM_Analysis_SpectralMatched.md) |

The remaining tools are documented in their module docstrings (`--help` gives
the option list):

- `select_ensemble_seeds.py` — set-level selection; the solver is described at
  length in `ensemble_selection.py`.
- `rank_displacement.py` — see [Step 6](#6-displacement-ranking--rank_displacementpy).
- `download_seeds.py --picker-cut` — FilterPicker5 cut mode (see Step 3).

Man pages still reference the historical `Input_SMS/` / `Output_SMS/` folder
names; the code derives them from `SUFFIX` as `Input{SUFFIX}/` and
`Output{SUFFIX}/`. Where they disagree, the code and this README are current.

---

## Repository structure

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
│   ├── Input_first_test_Ak2014/          ← target + seed accelerograms + RUN*.inp
│   ├── Input_F001 … Input_FNNN           ← rspm09 batch files
│   ├── Output_first_test_Ak2014/         ← matched .acc/.rsp/.unm + Corr_*
│   ├── Seed/                             ← ESM archive + RotD50 analysis
│   ├── Ensemble_first_test_Ak2014/       ← set-level selection output
│   ├── Figures/                          ← target spectra plots
│   ├── Figures_first_test_Ak2014/        ← matching + IM figures
│   ├── Figures_DISP/                     ← displacement rankings
│   └── rspm09                            ← RSPMatch executable
│
└── src/                                  ← source code
    ├── generate_configs.py               ← selection → configs
    ├── compute_targetspectra.py          ← GMPE target spectra (OpenQuake)
    ├── download_seeds.py                 ← ESM search, trimming, record ranking
    ├── select_ensemble_seeds.py          ← set-level (ensemble-mean) selection
    ├── ensemble_selection.py             ← selection/scaling solver library
    ├── Matching_handle.py                ← RSPMatch workflow manager
    ├── Visualize.py                      ← matching figures
    ├── IM_Analysis_SpectralMatched.py    ← intensity-measure analysis
    ├── rank_displacement.py              ← displacement ranking / QA
    ├── signal_analysis.py                ← waveform & IM library
    ├── gmpe.py                           ← GMPE evaluation helpers
    ├── plot_par.py                       ← plotting helpers
    └── rspm09                            ← RSPMatch executable
```

---

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `ModuleNotFoundError: numpy / obspy / pyrotd` | Wrong interpreter. Use one with the full analysis stack (e.g. Anaconda `python3.13`), not a bare venv. |
| `FileNotFoundError: ~/openquake/bin/python` | OpenQuake is not installed where the script expects it. |
| `no seed accelerogram (file*.acc) found` | Run from `Exemple/` and generate seeds first; `Matching_handle.py` **only** discovers `file*.acc` names. |
| ESM returns 401/403 or an empty flatfile | Missing/expired `~/.esmtoken`, or a scenario too tight — check the tier log / relax `--min-seeds`. |
| Target spectrum looks truncated | The GSIM native period range is narrower than 0.25–33 Hz; the `.tgt` is clipped (never extrapolated) and a warning is printed. |
| `rspm09: Permission denied` | `chmod +x rspm09`. |
| `-n N` larger than the seeds present | A warning is printed; missing indices fall back to `fileNNN.acc` names. |
| `--picker-cut`: picker library not found | Build `libpicker.*` and point `--picker-lib` / `$PICKER_LIB` at it, or use `--cut-seed-method arias`. |
| `--max-scale 8` refused | Values above 6.0 need `--force-scale`: beyond that the record no longer represents its ground motion. |
| `rank_displacement.py -k Corr` finds nothing | Run `IM_Analysis_SpectralMatched.py` first — it writes the `Corr_RUN*` files. |
| Ensemble band reported `NOT satisfied` | Pool too small or `--n-spectra` too low; enlarge `--pool-size` / `--n-spectra` or relax `--mean-band`. |

---

## Dependencies & references

**Software**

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

**Methods**

- **RSPMatch** — Abrahamson (1992); Hancock et al. (2006), *An improved method of
  matching response spectra of recorded earthquake ground motion using wavelets*.
- **RotD50** — Boore (2010), *Orientation-independent, nongeometric-mean measures
  of seismic intensity from two horizontal components of motion*, BSSA 100.
- **Arias intensity** — Arias (1970), *A measure of earthquake intensity*.
- **Spectral-shape checks** — ASCE 7-16 and EN 1998-1 (EC8) style rule: the
  average spectrum shall stay within a band of the target at every period.
- **FilterPicker5** — Lomax, Satriano & Vassallo (2012), used by `--picker-cut`.

---

## Licence

GNU General Public License v3 — see [`LICENSE`](./LICENSE).
Copyright (C) 2010-2022 Maria LANCIERI.
