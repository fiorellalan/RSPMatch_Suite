# `IM_Analysis_SpectralMatched.py` — Intensity Measure Analysis

**Purpose:** Compute and visualise a comprehensive set of ground-motion
Intensity Measures (IMs) on both the original seed and the RSPMatch‑matched
accelerogram.  Results are compared against empirical predictions from
regression models.

The code is based on `signal_analysis` (the `mytools` class), which provides
the core IM computation routines.  See the
[Seismic-Intensity-Measure](https://github.com/fiorellalan/Seismic-Intensity-Measure)
library for the underlying implementation.

---

## 1. How to Launch

```bash
# From the Exemple/ directory, after Matching_handle.py has been run:
python ../src/IM_Analysis_SpectralMatched.py configs/config_first_test_Ak2014.json
```

**Prerequisites:**
- `Matching_handle.py all` must have been run so that `Output_SMS/` contains
  the matched `.acc` files from the last RUN (RUN4).
- The config JSON must point to the correct `SUFFIX`, `INPUT_DIR`, and
  `OUTPUT_DIR`.

---

## 2. Position in the Workflow

```
Matching_handle.py <config.json> all       ← spectral matching (RUN1–RUN4)
       ↓
IM_Analysis_SpectralMatched.py <config.json>   ← THIS SCRIPT
       ↓
  Output: Figures{SUFFIX}/
  ├── FIG_IM_RUN4_{SUFFIX}_F{NNN}.pdf      ← detailed IM figure (4×4 panels)
  └── Tmatch_RUN4_{SUFFIX}_F{NNN}.pdf       ← parameter comparison figure
```

---

## 3. Algorithm — Step by Step

### Step 1 — Read Configuration

Loads the same JSON config used by `Matching_handle.py`:

| Field | Usage |
|-------|-------|
| `SUFFIX` | Directory naming (`Input{SUFFIX}`, `Output{SUFFIX}`, `Figures{SUFFIX}`) |
| `INPUT_DIR` | Where target `.tgt` and seed `.acc` files are stored |
| `OUTPUT_DIR` | Where matched `.acc` and `.rsp` files from `rspm09` are stored |
| `TARGET_FILE` | Target spectrum filename |
| `NUM_FILES` | Number of F‑files |
| `NUM_RUNS` | Number of runs (the last run = final matched result) |
| `SCENARIO` | Magnitude and distance for empirical predictions |

### Step 2 — Read Target Spectrum

Reads the GMPE target spectrum (`.tgt`) and converts units:

$$PSA_{target}(f) = SA_{tgt}(f) \\times 980 \\;\\text{(cm/s}^2\\text{)}$$

Periods are computed as $T = 1/f$.

### Step 3 — Loop Over Matched Accelerograms

Scans `Output_SMS/` for all `RUN{NUM_RUNS}{SUFFIX}_F*.acc` files (the final
run output for each F‑number).  For each file, the script:

1. Reads the matched accelerogram (PEER `.acc` format)
2. Reads the original seed accelerogram from `Input{SUFFIX}/`
3. Reads the `.rsp` response-spectrum output from `rspm09`

### Step 4 — Baseline Correction and Filtering

Both seed and matched accelerograms are processed through `tool.baseline()`:

- **Baseline correction** — removes long-period drift
- **Bandpass filter** — between `fminu` and `fmaxu` (automatically determined)
- **Integration** — acceleration → velocity → displacement

The corrected matched acceleration is saved as `Corr_RUN4{SUFFIX}_F{NNN}.acc`.

### Step 5 — Compute Intensity Measures

All IMs are computed via `signal_analysis.mytools` methods:

| IM | Method | Description | Unit |
|----|--------|-------------|------|
| **PGA** | `tool.pga()` | Peak Ground Acceleration: $\max\|a(t)\|$ | cm/s² |
| **PGV** | `tool.pgv()` | Peak Ground Velocity: $\max\|v(t)\|$ | cm/s |
| **PGD** | `tool.pgd()` | Peak Ground Displacement: $\max\|d(t)\|$ | cm |
| **CAV** | `tool.cav()` | Cumulative Absolute Velocity: $\int_0^T \|a(t)\| dt$ | cm/s |
| **SCAV** | `tool.cav()` | Standardized CAV (EPRI 2006) — 0.025 g threshold per 1 s window | cm/s |
| **BCAV** | `tool.cav()` | Bracketed CAV (RFS V.II) — 5% g threshold | cm/s |
| **Arias** | `tool.arias()` | Arias Intensity: $\frac{\pi}{2g} \int_0^T a(t)^2 dt$ | cm/s |
| **Husid** | `tool.arias()` | Husid duration: time between 5% and 95% of Arias | s |
| **PSA** | `tool.response()` | Pseudo-acceleration response spectrum (5% damping) | cm/s² |
| **PSV** | `tool.response()` | Pseudo-velocity response spectrum (5% damping) | cm/s |
| **SPI** | `tool.specint('sa')` | Spectral Intensity: $\int_{0.1}^{0.5} PSA(T) dT$ | cm/s |
| **HI** | `tool.specint('psv')` | Housner Intensity: $\int_{0.1}^{2.5} PSV(T) dT$ | cm |
| **PSD** | `scipy.signal.welch` | Power Spectral Density via Welch's method | — |
| **Stockwell** | `tool.stockwell()` | Time-frequency Stockwell (S-) transform | — |

### Step 6 — Empirical Predictions

Regression models from `signal_analysis` provide reference values with
uncertainty bounds:

| Model | Method | Input |
|-------|--------|-------|
| PGA | `tool.reg_pga(mag, dist)` | $M_w$, $R_{hyp}$ |
| PGV | `tool.reg_pgv(mag, dist, "roc")` | $M_w$, $R_{hyp}$ |
| Arias intensity | `tool.reg_arias(mag, dist)` | $M_w$, $R_{hyp}$ |
| CAV | `tool.reg_cav(mag, dist)` | $M_w$, $R_{hyp}$ |
| Husid duration | `tool.reg_dur(mag, dist)` | $M_w$, $R_{hyp}$ |

Each returns a `(mean, sigma)` pair used for the $\pm 1\sigma$ error bars.

### Step 7 — Figure 1: Detailed IM Analysis (`FIG_IM_*.pdf`)

A 4×4 grid of 16 panels summarising the matched waveform:

| Panel | Content |
|-------|---------|
| (0,0–1) | **Acceleration time-history** with PGA annotation |
| (1,0–1) | **Stockwell spectrogram** — log-frequency, colour = S-transform amplitude |
| (2,0–1) | **Velocity time-history** with PGV annotation |
| (3,0–1) | **Displacement** — matched (blue) vs seed (red) with PGD annotation |
| (0,2) | **CAV comparison** — SCAV, CAV, BCAV cumulative curves |
| (1,2) | **Power Spectral Density** — Welch estimate, grey = filtered bands |
| (2,2) | **Response spectrum** — log-log: matched PSA vs target, filtered bands |
| (3,2) | **Response spectrum** — linear y: matched PSA vs target on period axis |
| (0,3) | **Arias intensity** — cumulative curve with Husid duration |
| (1,3) | **Spectral Intensity (SPI)** — shaded area under PSA(T) from 0.1 to 0.5 s |
| (2,3) | **Housner Intensity (HI)** — shaded area under PSV(T) from 0.1 to 2.5 s |

<object data="../Exemple/Figures_first_test_Ak2014/FIG_IM_RUN4_first_test_Ak2014_F001.pdf" type="application/pdf" width="100%" style="max-width:600px; height:auto; min-height:300px;">
  <p>PDF preview not supported. <a href="../Exemple/Figures_first_test_Ak2014/FIG_IM_RUN4_first_test_Ak2014_F001.pdf">Download FIG_IM PDF</a></p>
</object>

### Step 8 — Figure 2: Parameter Comparison (`Tmatch_*.pdf`)

A two‑column figure comparing seed vs matched against empirical predictions:

- **Left column:** Bar plots of PGA, PGV, Arias, Husid, CAVbk on log₁₀ scale
  with $\pm 1\sigma$ prediction intervals. Red = seed, blue = matched.
- **Arias comparison:** Seed Arias (red) scaled by $(PGA_{mtc}/PGA_{seed})^2$
  vs matched Arias (blue).
- **Acceleration, velocity, displacement** overlaid (seed in black, matched in
  blue).
- **Response spectra** — target (black, with ±20% dashed bounds), matched
  (blue), seed (red).
- **Quality‑check traffic lights** — green if the matched IM falls within
  the prediction interval or tolerance; red otherwise.

Criteria tested:
- **Diff-Arias:** $|Arias_{seed\\cdot scaled} - Arias_{matched}| / Arias_{matched} < 20\\%$
- **PGA:** $\log_{10}(PGA_{mtc}) \in PGA_{pred} \pm \sigma_{PGA}$
- **PGV:** $\log_{10}(PGV_{mtc}) \in PGV_{pred} \pm \sigma_{PGV}$
- **Arias:** $\log_{10}(Arias_{mtc}) \in Arias_{pred} \pm 2\sigma_{Arias}$
- **Husid:** $\log_{10}(Husid_{mtc}) \in Husid_{pred} \pm 2\sigma_{Husid}$
- **CAVbk:** $\log_{10}(CAV_{mtc}) \in CAV_{pred} \pm 2\sigma_{CAV}$
- **Spec_Tol:** $\max|PSA_{mtc} - PSA_{target}| / PSA_{target} < 15\\%$

<object data="../Exemple/Figures_first_test_Ak2014/Tmatch_RUN4_first_test_Ak2014_F001.pdf" type="application/pdf" width="100%" style="max-width:600px; height:auto; min-height:300px;">
  <p>PDF preview not supported. <a href="../Exemple/Figures_first_test_Ak2014/Tmatch_RUN4_first_test_Ak2014_F001.pdf">Download Tmatch PDF</a></p>
</object>

---

## 4. Output Files

| File | Description |
|------|-------------|
| `Figures{SUFFIX}/FIG_IM_RUN4{SUFFIX}_F{NNN}.pdf` | 16‑panel detailed IM analysis (one per F‑file) |
| `Figures{SUFFIX}/Tmatch_RUN4{SUFFIX}_F{NNN}.pdf` | Seed vs matched comparison with quality check |
| `Output_SMS/Corr_RUN4{SUFFIX}_F{NNN}.acc` | Baseline‑corrected matched accelerogram |

---

## 5. Dependencies

| Package | Purpose | Source |
|---------|---------|--------|
| `signal_analysis` (local) | All IM routines (`pga`, `pgv`, `pgd`, `cav`, `arias`, `response`, `specint`, `stockwell`, regression models) | Part of the repository; also at [github.com/fiorellalan/Seismic-Intensity-Measure](https://github.com/fiorellalan/Seismic-Intensity-Measure) |
| `numpy` | Array operations, FFT | `pip install numpy` |
| `scipy` | Welch PSD, cumulative integration | `pip install scipy` |
| `matplotlib` | PDF figure output (IM panels, comparison plots) | `pip install matplotlib` |
| `plot_par` (local) | Helper plotting functions (`plot_wave`, `add_im`, `int_surf`, `ccmap`) | `src/NotYet/plot_par.py` |

---

## 6. Key Equations

| Concept | Formula |
|---------|---------|
| Peak Ground Acceleration | $PGA = \max_t \|a(t)\|$ |
| Peak Ground Velocity | $PGV = \max_t \|v(t)\|$ |
| Cumulative Absolute Velocity | $CAV = \int_0^T \|a(t)\| dt$ |
| Standardized CAV | $SCAV = \sum_{windows} \int \|a(t)\| dt \quad\text{if } \max\|a\|_{win} \geq 0.025g$ |
| Bracketed CAV | $BCAV = \int_{t_{>5\%g}}^{t_{<5\%g}} \|a(t)\| dt$ |
| Arias Intensity | $I_A = \frac{\pi}{2g} \int_0^T a(t)^2 dt$ |
| Husid duration | $D_{5-95} = t(0.95 I_A) - t(0.05 I_A)$ |
| Spectral Intensity | $SPI = \int_{0.1}^{0.5} PSA(T) dT$ |
| Housner Intensity | $HI = \int_{0.1}^{2.5} PSV(T) dT$ |
| Response spectrum (5% damping) | $SA(f) = \max_t \| \ddot{u}(t) \|$ via Newmark-$\beta$ |
| Quality: Arias scaling | $\alpha = \frac{PGA_{mtc}^2}{PGA_{seed}^2}$ |
