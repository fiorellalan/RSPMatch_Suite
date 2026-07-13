# `Visualize.py` — Spectral Matching Visualisation

**Purpose:** Generate multi‑page PDF plots comparing the original seed, the
RSPMatch‑matched accelerogram, and their response spectra and Stockwell
time‑frequency transforms.

---

## 1. How to Launch

```bash
# Called by Matching_handle.py (recommended):
python ../src/Matching_handle.py config_first_test_Ak2014.json visualize

# Direct invocation:
python3 ../src/NotYet/Visualize.py Input_F001 _first_test_Ak2014
```

**Arguments:**

| Argument | Description |
|----------|-------------|
| `input_file` | Path to an `Input_F{NNN}` batch file (required) |
| `suffix` | Config suffix (e.g. `_first_test_Ak2014`), used to name the output PDF directory |

**Note:** `rspm09` must have been run first to produce the `.acc`, `.rsp`,
and `.unm` files that `Visualize.py` reads.

---

## 2. Position in the Workflow

```
Matching_handle.py  rspm        ← runs rspm09 (produces .acc/.rsp/.unm)
       ↓
Matching_handle.py  visualize   ← calls Visualize.py for each batch file
  └── python3 Visualize.py Input_F001 {suffix}
       │
       ▼
  Figures{suffix}/
  └── Input_F{NNN}{suffix}.pdf   ← 4‑page PDF per batch file
```

`Visualize.py` is typically launched by `Matching_handle.py` (option
`visualize` or `all`), but can also be run directly.

See [`README_Matching_handle.md`](./README_Matching_handle.md) for the
full workflow context.

---

## 3. Algorithm — What the Script Does

### Step 1 — Read the batch file

The batch file (e.g. `Input_F001`) lists the number of RUNs and the path
to each RUN's `.inp` file:

```
4
Input_SMS/RUN1_first_test_Ak2014_F001.inp
Input_SMS/RUN2_first_test_Ak2014_F001.inp
Input_SMS/RUN3_first_test_Ak2014_F001.inp
Input_SMS/RUN4_first_test_Ak2014_F001.inp
```

### Step 2 — Parse each RUN's `.inp` file

For each RUN, the `.inp` file is parsed to extract:

| Line | Field | Example |
|------|-------|---------|
| 6 | Scale flag | `0` or `1` (determines header length) |
| 15 | Frequench match range | `Frequency range: 0.50 33.00` |
| 17 | Target spectrum path | `Input_SMS/target_first_test_Ak2014.tgt` |
| 18 | Input acc path | `Input_SMS/file001_VLMS_HNN.acc` |
| 19 | Output acc path | `Output_SMS/RUN1_first_test_Ak2014_F001.acc` |
| 20 | Output rsp path | `Output_SMS/RUN1_first_test_Ak2014_F001.rsp` |
| 21 | Output unm path | `Output_SMS/RUN1_first_test_Ak2014_F001.unm` |

### Step 3 — Read data

Four data sources are read for each RUN:

1. **Target spectrum** (`.tgt`) — frequency and SA values via `read_target()`
2. **Input accelerogram** (`.acc`) — original seed time series, PEER format, via `read_acc()`
3. **Output accelerogram** (`.acc`) — matched time series, PEER format, via `read_acc()`
4. **Response spectrum output** (`.rsp`) — RSPMatch text output containing target, computed, initial spectra, plus peak times per oscillator, via `read_rspout()`

### Step 4 — Generate the 4‑page PDF

The script creates **four** figures, each saved as one page of the output PDF:

#### Page 1 — Response spectra (`fig_rsp`)

One subplot per RUN, log‑log axes:
- **Black dashed line:** GMPE target spectrum (from `.tgt`)
- **Red line:** Matched spectrum (from `.rsp`)
- **Grey line:** Initial (seed) spectrum (from `.rsp`)
- **Annotation:** scale‑flag info and frequency‑match range

#### Page 2 — Accelerograms (`fig_acc`)

One subplot per RUN + 1 for the original seed:
- **Black line:** Acceleration time series
- **Red dots:** Peak oscillator times (from `.rsp`), indicating where
  the spectral matching added energy

#### Page 3 — Stockwell time‑frequency transforms (`fig_stock`)

One subplot per RUN + 1 for the original:
- **Colour map:** Amplitude of the Stockwell (S‑) transform
  $$S(t, f) = \\int_{-\\infty}^{\\infty} h(\\tau) \\cdot \\frac{|f|}{\\sqrt{2\\pi}} \\cdot e^{-\\frac{(t-\\tau)^2 f^2}{2}} \\cdot e^{-i 2\\pi f \\tau} d\\tau$$
- **Black circles:** Peak oscillator times vs frequency
- High‑amplitude regions show where the seismic energy is concentrated
  in time–frequency space

#### Page 4 — Difference analysis (`fig_diffe`)

Five subplots comparing original vs matched:

| Subplot | Content |
|---------|---------|
| 1 | Original (black) and matched (red) accelerograms overlaid |
| 2 | Difference: `original − matched` |
| 3 | Stockwell difference map: `|S_original| − |S_matched|` (green = original > matched, purple = matched > original) |
| 4 | Matched Stockwell transform |
| 5 | Original Stockwell transform |

### Step 5 — Save PDF

The 4‑page PDF is saved to:

```
Figures{suffix}/Input_F{NNN}{suffix}.pdf
```

---

## 4. Output Files

| File | Description |
|------|-------------|
| `Figures{suffix}/Input_F{NNN}{suffix}.pdf` | 4‑page visualisation PDF per batch file |

The PDF contains:
- **Page 1:** Response spectrum comparison (target, initial seed, matched) — one subplot per RUN
- **Page 2:** Acceleration time series with peak oscillator markers
- **Page 3:** Stockwell time‑frequency transforms
- **Page 4:** Difference analysis (time series, Stockwell difference)

---

## 5. File Formats Read

### PEER `.acc` (accelerogram)

```
EventName, Station, HNN
    npts          dt     npad
  acc_value_1  acc_value_2  ...
```

Parsed by `read_acc()`: extracts time vector and acceleration array,
removes the `npad` leading padding samples.

### RSPMatch `.rsp` (response spectrum output)

RSPMatch text output with spectral data starting after a header of
`index` lines (37 or 38, depending on the scale flag). Each data line:

```
freq(Hz)  period(s)  target_SA(g)  computed_SA(g)  initial_SA(g)  ...  peak_time(s)  ...
```

Parsed by `read_rspout()`: extracts frequency, target, computed, initial
spectra, and peak oscillator times.

### RSPMatch `.tgt` (target spectrum)

Same format as used by `download_seeds.py` — see
[`README_download_seeds.md`](./README_download_seeds.md) §6.

---

## 6. Dependencies

| Package | Purpose |
|---------|---------|
| `numpy` | Array operations |
| `scipy` | Signal processing (Stockwell transform via `signal_analysis`) |
| `matplotlib` | PDF figure generation (4 pages per batch file) |
| `signal_analysis` (local) | `mytools.stockwell()` for time‑frequency decomposition |
