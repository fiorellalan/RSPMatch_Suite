# `compute_targetspectra.py` — GMPE Target Spectrum Generation

**Purpose:** Compute target response spectra from Ground-Motion Prediction
Equations (GMPEs) using the OpenQuake hazard library, and save them in
RSPMatch-compatible `.tgt` format for use by `download_seeds.py`.

---

## 1. Workflow Position

```
generate_configs.py                     ← creates JSON configs
       ↓
compute_targetspectra.py <config.json>  ← THIS SCRIPT
       ↓
  ┌─────────────────────────────────────┐
  │  Outputs:                           │
  │  • Input_{event}_{gmpe}/            │
  │    └── target_{event}_{gmpe}.tgt    │
  │  • Figures/Alea_{event}events.pdf   │
  └─────────────────────────────────────┘
       ↓
download_seeds.py <config.json>         ← uses the .tgt as reference
```

---

## 2. Algorithm — Step by Step

### STEP 0 — OpenQuake Environment Activation

The script automatically switches to the OpenQuake Python environment:

```python
_OQ_ENV = os.path.expanduser("~/openquake/bin/python")
if not sys.executable.startswith(os.path.expanduser("~/openquake")):
    os.execv(_OQ_ENV, [_OQ_ENV] + sys.argv)
```

This ensures that `openquake.hazardlib` and all its dependencies are available.
The process is **replaced** by the OQ Python interpreter — no return to the
original environment after the script finishes.

### STEP 1 — Load Configuration

**Input:** a JSON config file (e.g. `config_first_test_Ak2014.json`).

The `SCENARIO` block supplies:

| Parameter | Description |
|-----------|-------------|
| `events` | Dict of event names → parameters (mag, depth, Epi, GMPE list) |
| `Vs30` | Time-averaged shear-wave velocity to 30 m (m/s) |
| `rake` | Rake angle (°) → faulting style |
| `dip` | Fault dip (°) |
| `Rx` | Horizontal distance from fault trace (km) |

Per-event parameters:

| Parameter | Description |
|-----------|-------------|
| `mag` / `magBT` | Moment magnitude (Mw) — `magBT` used for BergeThierry reference |
| `depth` / `depthBT` | Hypocentral depth (km) — `depthBT` used for BergeThierry |
| `Epi` | Epicentral distance (km) |
| `GMPElist` | List of GMPE full names (e.g. `["AkkarEtAlRhyp2014"]`) |
| `GMPE_CODE` | Short code for filenames (e.g. `"Ak2014"`) |

### STEP 2 — Frequency Grid Definition

The user-requested frequency range is hardcoded:

$$F_{MIN} = 0.25\\text{ Hz}, \\quad F_{MAX} = 33.0\\text{ Hz}, \\quad N_{PTS} = 100$$

A **reference grid** is defined as 100 points log-spaced over $[F_{MIN}, F_{MAX}]$:

$$f_{user}[i] = 10^{\\log_{10}(F_{MIN}) + i \\cdot \\frac{\\log_{10}(F_{MAX}) - \\log_{10}(F_{MIN})}{N_{PTS} - 1}}$$

This grid is used **only** to define min/max bounds — each GMPE is actually
computed on its **native period grid** (from the GMPE's `COEFFS` table in
OpenQuake), then clipped and interpolated.

### STEP 3 — BergeThierry 2003 Reference Spectrum

The **BergeThierryEtAl2003Ms** GMPE is always computed as a reference:

1. Its native periods are read from `COEFFS` via `_get_gmpe_native_periods()`
2. Periods are converted to frequencies: $f = 1 / T$
3. Frequencies are clipped to $[F_{MIN}, F_{MAX}]$
4. The GMPE is evaluated at these frequencies using `tool.computegmpe()`
5. The tectonic zone type is printed (e.g. "Active Shallow Crust")

The BergeThierry spectrum is plotted as a thick black line on the output figure
and serves as a reference against which the selected GMPEs can be compared.

### STEP 4 — GMPE Batch Computation

For each event, all GMPEs in the config's `GMPElist` are computed via:

```python
batch = tool.compute_batch(GMPElist, freq_user, mag, depth, Epi, Vs30,
                           dip=dip, rake=rake, Rx=Rx)
```

The `compute_batch()` method in `gmpe.py` does the following for each GMPE:

#### 4a. Geometry auto-computation

If not explicitly provided, missing distance metrics are auto-computed:

$$R_{jb} = Epi$$
$$\\text{width} = \\begin{cases}
10^{-1.61 + 0.41 M} & \\text{if } 30° \\leq rake \\leq 150° \\text{ (thrust)} \\\\
10^{-1.14 + 0.35 M} & \\text{if } -120° \\leq rake \\leq -60° \\text{ (normal)} \\\\
10^{-0.76 + 0.27 M} & \\text{otherwise (strike-slip)}
\\end{cases}$$
$$z_{tor} = \\max(depth - 0.6 \\cdot width \\cdot \\sin(dip \\cdot \\pi / 180), 0)$$
$$R_{rup} = \\sqrt{z_{tor}^2 + R_{jb}^2}$$

#### 4b. Native period selection

Each GMPE defines its supported SA periods in its `COEFFS` table (e.g.
`SA(0.01)`, `SA(0.02)`, …, `SA(4.0)` for periods in seconds).  The script:

1. Reads all SA periods from `COEFFS` via `_get_gmpe_native_periods()`
2. Converts to frequencies: $f = 1 / T$
3. Clips to the user's range $[F_{MIN}, F_{MAX}]$
4. Warns if the user range extends beyond the GMPE's native range

These **native frequencies** become the computation grid — no interpolation
at the GMPE level, only at the output stage.

#### 4c. GMPE evaluation (OpenQuake)

For each valid period $T$ in the native range:

1. Create an IMT object: `SA(T)` via `openquake.hazardlib.imt.from_string()`
2. Call `gmpe_inst.get_mean_and_stddevs(sites, rupture, distances, imt_obj, ['Total'])`
3. The mean is returned in **natural log space**; exponentiate to linear:

   $$\\mu_{SA}(T) = \\exp(\\text{mean}_\\ln)$$
   $$\\sigma_{+}(T) = \\exp(\\text{mean}_\\ln + \\sigma_{total})$$
   $$\\sigma_{-}(T) = \\exp(\\text{mean}_\\ln - \\sigma_{total})$$

4. Periods that raise exceptions (outside GMPE's valid range) are silently skipped

The site/rupture/distances contexts are populated with:

- **Site:** Vs30, z1pt0 (depth to 1.0 km/s), z2pt5 (depth to 2.5 km/s)
- **Rupture:** magnitude, hypo_depth, rake, dip, ztor
- **Distances:** rhypo, rjb, rrup, rx, ry0, repi, …

The z1pt0 and z2pt5 are inferred from Vs30 using the Boore-Joyner (1997)
relationships when not explicitly provided.

### STEP 5 — Interpolation to 100-Point Grid

Each GMPE's native frequencies define its valid range $[f_{min}^{gmpe}, f_{max}^{gmpe}]$.
The intersection of this range with the user range is:

$$f_{min} = \\max(f_{min}^{gmpe}, F_{MIN})$$
$$f_{max} = \\min(f_{max}^{gmpe}, F_{MAX})$$

A **100-point log-spaced grid** is created over this truncated range:

$$f_{grid}[i] = 10^{\\log_{10}(f_{min}) + i \\cdot \\frac{\\log_{10}(f_{max}) - \\log_{10}(f_{min})}{99}}$$

The native spectrum is interpolated onto this grid using **linear interpolation**
in log-log space (via `np.interp` after sorting native frequencies ascending).
This ensures:

- **Exactly 100 points** in every `.tgt` file
- **No extrapolation** — the grid is always within the GMPE's valid range
- **Smooth curves** for the RSPMatch engine

### STEP 6 — Figure Generation

A multi-panel PDF figure is created in `Figures/Alea_{event}events.pdf`:

- One subplot per event
- Log-log axes (frequency vs SA in g)
- **Black line:** BergeThierry 2003 reference
- **Coloured lines:** each GMPE in the list (distinct colours from the `Blues` colormap)
- **Legend:** GMPE short codes
- **Grid:** both major and minor

### STEP 7 — Target Spectrum File Output

For each event/GMPE pair, a `.tgt` file is written to:

```
Input_{event}_{GMPE_CODE}/target_{event}_{GMPE_CODE}.tgt
```

The RSPMatch `.tgt` format:

```
target_first_test_Ak2014.tgt     ← header (filename)
        100 1                    ← npts, 1 (100 frequency points)
0.050000                         ← damping ratio (5%)
    0.250000 0 1000 2.512883e-03 ← freq(Hz)  0  1000  SA(g)
    0.261904 0 1000 2.610909e-03
    ...
```

Each file contains exactly 100 frequency–SA pairs.

---

## 3. Frequency Handling Summary

```
User request:  FMIN=0.25 Hz  FMAX=33.0 Hz  NPTS=100
                     │
                     ▼
          f_user = logspace(0.25, 33.0, 100)
                     │
          ┌──────────┴──────────┐
          ▼                     ▼
  BergeThierry 2003       Selected GMPEs (e.g. Ak2014)
          │                     │
          ▼                     ▼
  Read native periods     Read COEFFS native periods
  from COEFFS             from OpenQuake
          │                     │
          ▼                     ▼
  Clip to [FMIN, FMAX]    Clip to [FMIN, FMAX]
          │                     │
          ▼                     ▼
  Compute GMPE on          Compute GMPE on
  clipped native grid      clipped native grid
          │                     │
          ▼                     ▼
  ──────────── Interpolate to 100-point log grid ────────────
                              │
                              ▼
                    Write .tgt file (100 pts)
```

Key principles:
- **Each GMPE is evaluated only at its own native periods** — no extrapolation
- The 100-point output grid is **always within** the GMPE's valid range
- If a GMPE's range is shorter than $[F_{MIN}, F_{MAX}]$, the user is warned
- The `.tgt` file always has exactly 100 points (fewer if `NPTS` is changed)

---

## 4. Output Files

| File | Description |
|------|-------------|
| `Input_{event}_{GMPE_CODE}/target_{event}_{GMPE_CODE}.tgt` | Target spectrum in RSPMatch format (100 pts) |
| `Figures/Alea_{event}_events.pdf` | Log-log plot of GMPE spectra vs frequency |

### Example output structure

```
Exemple/
├── Input_first_test_Ak2014/
│   └── target_first_test_Ak2014.tgt
├── Input_first_test_Ch2020Asc/
│   └── target_first_test_Ch2020Asc.tgt
├── Input_first_test_HA2020Asc/
│   └── target_first_test_HA2020Asc.tgt
├── Input_first_test_La2019_RUP_OMO/
│   └── target_first_test_La2019_RUP_OMO.tgt
└── Figures/
    └── Alea_first_testevents.pdf
```

---

## 5. Usage

```bash
# From the Exemple/ directory:
python ../src/NotYet/compute_targetspectra.py configs/config_first_test_Ak2014.json

# With interactive figure display (doesn't close automatically):
python ../src/NotYet/compute_targetspectra.py --show config_first_test_Ak2014.json
```

---

## 6. Dependencies

| Package | Required | Purpose | Source |
|---------|----------|---------|--------|
| [OpenQuake Engine](https://github.com/gem/oq-engine) | **Yes** | GMPE computation via `openquake.hazardlib.gsim` and `openquake.hazardlib.imt`. Provides the GMPE implementations (AkkarEtAlRhyp2014, BergeThierryEtAl2003Ms, etc.) and the site/rupture/distance context classes. The script runs inside the OQ Python environment (`~/openquake/bin/python`). | `pip install openquake` or [github.com/gem/oq-engine](https://github.com/gem/oq-engine) |
| `numpy` | **Yes** | Array operations, log-spaced grids, interpolation | `pip install numpy` |
| `matplotlib` | **Yes** | PDF figure output (spectra comparison plot) | `pip install matplotlib` |
| `gmpe.py` (local) | **Yes** | `gmmtools` class with `computegmpe()`, `compute_batch()`, `_get_gmpe_native_periods()`. Located at `src/NotYet/gmpe.py`. | Part of the repository |

---

## 7. Config File Reference

Minimal example (`config_first_test_Ak2014.json`):

```json
{
  "_comment": "Config for first_test / AkkarEtAlRhyp2014 (Ak2014)",
  "SUFFIX": "_first_test_Ak2014",
  "TARGET_FILE": "target_first_test_Ak2014.tgt",
  "SCENARIO": {
    "events": {
      "first_test": {
        "Epi": 10,
        "depth": 12,
        "mag": 5.6,
        "depthBT": 10,
        "magBT": 5.6,
        "GMPElist": ["AkkarEtAlRhyp2014"],
        "GMPE_CODE": "Ak2014"
      }
    },
    "Vs30": 980,
    "rake": 0,
    "dip": 90,
    "Rx": -1
  }
}
```

| Field | Description |
|-------|-------------|
| `SUFFIX` | Appended to filenames and directory names |
| `TARGET_FILE` | Output `.tgt` filename (written to `Input{SUFFIX}/`) |
| `events.{name}.magBT` | Magnitude for BergeThierry reference (may differ from `mag`) |
| `events.{name}.depthBT` | Depth for BergeThierry reference (may differ from `depth`) |
| `GMPElist` | Array of GMPE full names (must match OQ `get_available_gsims()` keys) |
| `GMPE_CODE` | Short code used in output directory/filename |

---

## 8. Key Equations

| Concept | Formula |
|---------|---------|
| Hypocentral distance | $R_{hyp} = \\sqrt{Epi^2 + depth^2}$ |
| User frequency grid | $f_{user}[i] = 10^{\\log_{10}(F_{MIN}) + i \\cdot \\frac{\\log_{10}(F_{MAX}) - \\log_{10}(F_{MIN})}{N_{PTS} - 1}}$ |
| Native frequency clip | $f_{min} = \\max(f_{min}^{gmpe}, F_{MIN}), \\quad f_{max} = \\min(f_{max}^{gmpe}, F_{MAX})$ |
| Output grid (100 pts) | $f_{grid}[i] = 10^{\\log_{10}(f_{min}) + i \\cdot \\frac{\\log_{10}(f_{max}) - \\log_{10}(f_{min})}{99}}$ |
| GMPE mean (OQ output) | $\\mu_{SA} = \\exp(\\text{mean}_\\ln)$ |
| RSPMatch .tgt format | `freq  0  1000  SA(g)` — 100 lines per file |
| Rupture width (SS) | $\\log_{10}(width) = -0.76 + 0.27 M$ |
| Rupture width (normal) | $\\log_{10}(width) = -1.14 + 0.35 M$ |
| Rupture width (thrust) | $\\log_{10}(width) = -1.61 + 0.41 M$ |
| ztor | $z_{tor} = \\max(depth - 0.6 \\cdot width \\cdot \\sin(dip), 0)$ |
| Rrup | $R_{rup} = \\sqrt{z_{tor}^2 + R_{jb}^2}$ |
