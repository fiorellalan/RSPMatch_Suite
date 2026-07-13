# `Matching_handle.py` — Spectral Matching Workflow Manager

**Purpose:** Master workflow manager for the RSPMatch spectral‑matching
engine (`rspm09`). Generates input files, launches the matching executable,
and triggers visualisation — all from a single JSON config.

---

## 1. How to Launch

```bash
# From the Exemple/ directory:
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json runfile
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json batch
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json rspm
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json visualize

# Or do everything in one command:
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all

# Show help:
python ../src/Matching_handle.py --help
```

**Options:**

| Option | Action |
|--------|--------|
| `runfile` | Generate RUN1–RUN4 `_SMS_F*.inp` files (default) |
| `batch` | Generate `Input_F*` batch files for rspm09 |
| `rspm` | Launch rspm09 for all batch files |
| `visualize` | Launch `Visualize.py` for all batch files |
| `all` | `runfile` → `batch` → `rspm` → `visualize` in sequence |

---

## 2. Position in the Workflow

```
GMPE_selection library                     ← choose GMPEs
       ↓
generate_configs.py                        ← create JSON configs
       ↓
compute_targetspectra.py <config.json>     ← GMPE target spectrum
       ↓
download_seeds.py <config.json>            ← seed waveform selection
       ↓
┌──────────────────────────────────────────────────────────┐
│  Matching_handle.py  <config.json> [option]              │
│                                                          │
│  Options:                                                │
│    runfile    Generate RUN1–RUN4 _SMS_F*.inp files       │
│    batch      Generate Input_F* batch files              │
│    rspm       Launch rspm09 for all batch files          │
│    visualize  Launch Visualize.py for all batch files    │
│    all        runfile → batch → rspm → visualize         │
└──────────────────────────────────────────────────────────┘
       ↓
  Output_SMS/                              ← matched waveforms
  Figures_SMS/                             ← visualisation PDFs
```

The input to this workflow is the `Input{SUFFIX}/` directory produced by
`download_seeds.py`, containing:
- `target_{event}_{gmpe}.tgt` — GMPE target spectrum
- `file{NNN}_{STATION}_{CHANNEL}.acc` — α‑scaled seed waveforms

---

## 3. Algorithm — Step by Step

```bash
# From the Exemple/ directory:
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json runfile
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json batch
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json rspm
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json visualize

# Or do everything in one command:
python ../src/Matching_handle.py configs/config_first_test_Ak2014.json all
```

---

### Option `runfile` — Generate RUN1–RUN4 `.inp` files

Creates one `.inp` file per (RUN × F-number) combination in `Input_SMS/`.

Each `.inp` file contains:

```
Line  1–16    Header parameters (see §4)
Line 17       Target spectrum path (.tgt)
Line 18       Input accelerogram path (.acc)
Line 19       Output accelerogram path (.acc)
Line 20       Output response spectrum path (.rsp)
Line 21       Output unmatched spectrum path (.unm)
```

#### Header template (16 lines)

```
{iterations}        \maximum no. of iterations
{tolerance}         \tolerance for maximum mismatch
{convergence_damping} \convergence damping
{model}             \model (1, 6 or 7)
{alpha_model}       \alpha model (a1, a2, f1, f2)
{scale_flag}        \scale flag (0=no, 1=yes, 2=yes but once)
{interpolate}       \interpolate flag
{min_eigenvalue}    \minimum eigenvalue
{group_size}        \group size
{max_freq}          \max frequency
{fband}             \fBand, nPole (not used for model 7)
{mod_pga}           \Mod PGA (not used for model 7)
{randomize}         \randomize target? (iSeed, ranFactor)
{freq_match}        \freqMatch
{baseline}          \baseline correction flag (not used for model 7)
{scale_factor}      \scale factor
```

#### Footer (3–5 lines)

| Line | RUN1 | RUNx (x > 1) |
|------|------|--------------|
| Target | `Input_SMS/target_{suffix}.tgt` | same |
| Input acc | Nth `file*.acc` from `Input_SMS/` (sorted by file number) | `Output_SMS/RUN{x-1}_{suffix}_F{NNN}.acc` (previous run output) |
| Output acc | `Output_SMS/RUN1_{suffix}_F{NNN}.acc` | `Output_SMS/RUN{x}_{suffix}_F{NNN}.acc` |
| Output rsp | `Output_SMS/RUN1_{suffix}_F{NNN}.rsp` | `Output_SMS/RUN{x}_{suffix}_F{NNN}.rsp` |
| Output unm | `Output_SMS/RUN1_{suffix}_F{NNN}.unm` | `Output_SMS/RUN{x}_{suffix}_F{NNN}.unm` |

#### RUN configuration (from config JSON)

| RUN | Iterations | Scale | Freq match | Notes |
|-----|-----------|-------|------------|-------|
| 1 | 20 | 2 (scale once) | 1.0–33 Hz | First pass, `tolerance_f001=0.15` for file001 |
| 2 | 20 | 0 (no scaling) | 0.5–33 Hz | Wider frequency band |
| 3 | 30 | 0 | 0.1–33 Hz | More iterations, full band |
| 4 | 40 | 0 | 0.25–33 Hz | Final refinement |

#### File naming

```
Input_SMS/
├── RUN1_first_test_Ak2014_F001.inp
├── RUN1_first_test_Ak2014_F002.inp
├── ...
├── RUN2_first_test_Ak2014_F001.inp
└── ...
```

---

### Option `batch` — Generate Input_FXXX batch files

Creates one batch file per F-number in `BASE_DIR`. Each batch file lists the
RUN `.inp` files that `rspm09` processes sequentially:

```
4                                   ← NUM_RUNS
Input_SMS/RUN1_first_test_Ak2014_F001.inp
Input_SMS/RUN2_first_test_Ak2014_F001.inp
Input_SMS/RUN3_first_test_Ak2014_F001.inp
Input_SMS/RUN4_first_test_Ak2014_F001.inp
```

Generated files:

```
Input_F001  ← batch file for F001 (contains RUN1–RUN4 paths)
Input_F002
...
Input_F010
```

---

### Option `rspm` — Launch rspm09

For each `Input_F{NNN}` batch file, pipes its path to the `rspm09` executable:

```bash
echo 'Input_F001' | ./rspm09
```

`rspm09` reads the batch file, processes all RUNs sequentially, and writes
output to `Output_SMS/`. The executable is located at `Exemple/rspm09`.

---

### Option `visualize` — Launch Visualize.py

For each `Input_F{NNN}` batch file, calls:

```bash
python3 Visualize.py Input_F001 {SUFFIX}
```

See [`README_Visualize.md`](./README_Visualize.md) for details.

---

### Option `all` — Full Pipeline

Runs `runfile` → `batch` → `rspm` → `visualize` sequentially with a single
command. Equivalent to:

```bash
python Matching_handle.py config.json runfile
python Matching_handle.py config.json batch
python Matching_handle.py config.json rspm
python Matching_handle.py config.json visualize
```

---

## 4. Output Files

| Directory | Files | Description |
|-----------|-------|-------------|
| `Input_SMS/` | `RUN{1..4}_{suffix}_F{001..N}.inp` | RSPMatch input files (header + paths) |
| `Output_SMS/` | `RUN{1..4}_{suffix}_F{NNN}.acc` | Matched accelerograms (time series) |
| | `RUN{1..4}_{suffix}_F{NNN}.rsp` | Matched response spectra |
| | `RUN{1..4}_{suffix}_F{NNN}.unm` | Unmatched response spectra |
| `BASE_DIR/` | `Input_F{001..N}` | Batch files listing RUN `.inp` paths |
| `Figures{suffix}/` | `Input_F{NNN}{suffix}.pdf` | Visualisation PDFs (from Visualize.py) |

### Example output structure

```
Exemple/
├── Input_SMS/
│   ├── RUN1_first_test_Ak2014_F001.inp
│   ├── RUN1_first_test_Ak2014_F002.inp
│   ├── ... (RUN1–RUN4 × 10 files = 40 .inp files)
│
├── Output_SMS/
│   ├── RUN1_first_test_Ak2014_F001.acc
│   ├── RUN1_first_test_Ak2014_F001.rsp
│   ├── RUN1_first_test_Ak2014_F001.unm
│   ├── RUN2_first_test_Ak2014_F001.acc
│   ├── ... (RUN1–RUN4 × F001–F010 × 3 file types)
│
├── Input_F001  ← batch file
├── Input_F002
├── ...
├── Input_F010
│
└── Figures_first_test_Ak2014/
    └── Input_F001_first_test_Ak2014.pdf
    └── ...
```

---

---

## 5. Dependencies

| Component | Purpose | Location |
|-----------|---------|----------|
| `rspm09` | Fortran spectral‑matching executable ([RSPMatch21](https://github.com/abrahamson/RSPMatch21)) | `Exemple/rspm09` |
| `Visualize.py` | PDF visualisation of matching results | [`src/NotYet/Visualize.py`](./README_Visualize.md) |
| Config JSON | Scenario parameters, RUN config, file paths | `Exemple/configs/*.json` |
