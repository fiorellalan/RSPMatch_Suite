# `generate_configs.py` — RSPMatch Config File Generator

**Purpose:** Reads a GMPE selection file and produces one JSON config file per
event/GMPE pair, ready for the rspmatch workflow (target spectrum computation,
seed selection, and spectral matching).

---

## 1. How to Launch

```bash
# From the Exemple/ directory:
python ../src/generate_configs.py

# Use a custom selection file:
python ../src/generate_configs.py --selection-file my_list.json

# Single config with ALL GMPEs from catalogue (for batch target computation):
python ../src/generate_configs.py --all

# Show help:
python ../src/generate_configs.py --help
```

**Important:** the script must be run from the `Exemple/` directory so it can
find the selection file and write configs into `Exemple/configs/`.

---

## 2. Position in the Workflow

```
GMPE_selection.py                           ← creates first_test_selection.json
       ↓
generate_configs.py                         ← THIS SCRIPT
       ↓
  Output: configs/config_{event}_{GMPE_CODE}.json
       ↓
compute_targetspectra.py <config.json>      ← GMPE target spectrum
       ↓
download_seeds.py <config.json>             ← seed waveform selection
       ↓
Matching_handle.py <config.json> all        ← spectral matching
```

---

## 3. Input: The GMPE Selection File (`first_test_selection.json`)

The script requires a **selection JSON file** (default: `first_test_selection.json`).
This file lists which GMPEs to use for each event.  Example from the repository:

```json
{
  "first_test": [
    ["Ak2014",          "AkkarEtAlRhyp2014"],
    ["Ch2020Asc",       "ChaoEtAl2020Asc"],
    ["HA2020Asc",       "HassaniAtkinson2020Asc"],
    ["La2019_RUP_OMO",  "LanzanoEtAl2019_RUP_OMO"]
  ]
}
```

Each entry is `[shortcode, full_GMPE_name]`:
- **shortcode** — used in output file/directory names (e.g. `Ak2014`)
- **full name** — must match an OpenQuake GSIM key (e.g. `AkkarEtAlRhyp2014`)

### How to create the selection file

The selection file can be created with the [`GMPE_Selection`](https://github.com/fiorellalan/GMPE_Selection)
library, which provides a graphical interface for picking GMPEs and saving
the selection in the required JSON format.

If the file is missing, the script exits with:

```
  ⚠ Selection file 'first_test_selection.json' not found.
     Run 'src/GMPE_selection.py' first to create it.
```

The optional `--selection-file` flag allows using a different file.

---

## 4. Algorithm — What the Script Does

### Step 1 — Load the GMPE selection

`_load_selection()` reads the JSON file and converts it to an internal format:
`{event_name: [(fullname, shortcode), …], …}`. Backward‑compatible with
plain‑string lists (where shortcode = full name).

### Step 2 — For each event/GMPE pair, build a config

The script defines a standard config template:

| Field | Source | Description |
|-------|--------|-------------|
| `SUFFIX` | `_{event}_{GMPE_CODE}` | Used for all file/directory names |
| `NUM_FILES` | 10 (hardcoded) | Number of seed files |
| `NUM_RUNS` | 4 (hardcoded) | Number of RSPMatch runs |
| `TARGET_FILE` | `target{suffix}.tgt` | Target spectrum filename |
| `RUN_CONFIG` | Hardcoded (see below) | Per‑run parameters |
| `FIXED_HEADER` | Hardcoded | RSPMatch header parameters |
| `SCENARIO.events` | From EVENT_PARAMS + GMPElist | Event scenario |
| `SCENARIO.Vs30` | 980 m/s (hardcoded) | Shear‑wave velocity |
| `SCENARIO.rake` | 0° (hardcoded) | Rake angle |
| `SCENARIO.dip` | 90° (hardcoded) | Fault dip |
| `SCENARIO.Rx` | −1 (hardcoded) | Distance metric |

### Step 3 — Save each config as a JSON file

Output: `Exemple/configs/config_{event}_{GMPE_CODE}.json`

For the `first_test_selection.json` example above, this produces:

```
configs/config_first_test_Ak2014.json
configs/config_first_test_Ch2020Asc.json
configs/config_first_test_HA2020Asc.json
configs/config_first_test_La2019_RUP_OMO.json
```

### `--all` mode

When `--all` is passed, the script reads every GMPE name from
`gmpe_catalogue.csv` and creates a single config file that lists all of
them in `GMPElist`.  This is used by `compute_all_targetspectra.py` to
generate targets for every GMPE at once.

---

## 5. Output Files

| File | Description |
|------|-------------|
| `configs/config_{event}_{GMPE_CODE}.json` | JSON config for one event/GMPE pair |

The config file is the input to:
- `compute_targetspectra.py` (target spectrum)
- `download_seeds.py` (seed selection)
- `Matching_handle.py` (spectral matching)

---

## 6. Dependencies

| Package | Purpose |
|---------|---------|
| `json` (stdlib) | Reading selection file, writing config |
| `csv` (stdlib) | Reading GMPE catalogue (for `--all`) |
| [`GMPE_Selection`](https://github.com/fiorellalan/GMPE_Selection) | Graphical tool to create the selection file | External library |
| `first_test_selection.json` | GMPE selection file (created via `GMPE_Selection`) | From `Exemple/` |
| `gmpe_catalogue.csv` | Catalogue of all available GMPEs (for `--all`) | From `Exemple/` |
