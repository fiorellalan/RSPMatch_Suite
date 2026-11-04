#!/usr/bin/env python3
"""
generate_configs.py —  Generate rspmatch config files from a GMPE selection.

Reads a selection file (default: gmpe_selection.json) created by
GMPE_selection.py and produces one JSON config file per event/GMPE
pair, ready for the rspmatch workflow.

Usage:
  # Generate configs from saved selection:
  python src/generate_configs.py

  # Use a custom selection file:
  python src/generate_configs.py --selection-file my_list.json

  # Single config with ALL GMPEs (for compute_all_targetspectra.py):
  python src/generate_configs.py --all
"""

#
# RSPMatch Spectral Matching - Ground Motion Selection and Spectral Matching
# Copyright (C) 2010-2022 Maria LANCIERI
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

import csv
import json
import os
import sys

# ── Events & file paths ───────────────────────────────────────
EVENTS = ["first_test"]
SELECTION_FILE = "first_test_selection.json"

OUTPUT_DIR = "configs"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ═══════════════════════════════════════════════════════════════
#  rspmatch base parameters
# ═══════════════════════════════════════════════════════════════

FIXED_HEADER = {
    "convergence_damping": 1.0,
    "model": 7,
    "alpha_model": "1.25 0.25 1.0 4.0",
    "interpolate": 1,
    "min_eigenvalue": "1.0e-04",
    "group_size": 30,
    "max_freq": 50.0,
    "fband": "0.0 0.0 4",
    "mod_pga": 0,
    "randomize": "0  0.0",
    "baseline": 0,
}

RUN_CONFIG = {
    "1": {"iterations": 20, "scale_factor": 1, "tolerance_default": 0.05,
          "tolerance_f001": 0.15, "scale_flag": "2  0.", "freq_match": "1.0  33.",
          "use_target": True},
    "2": {"iterations": 20, "scale_factor": 1, "tolerance_default": 0.05,
          "scale_flag": "0  0.", "freq_match": "0.5  33.", "use_target": True},
    "3": {"iterations": 30, "scale_factor": 1, "tolerance_default": 0.05,
          "scale_flag": "0  0.", "freq_match": "0.1  33.", "use_target": True},
    "4": {"iterations": 40, "scale_factor": 1, "tolerance_default": 0.05,
          "scale_flag": "0  0.", "freq_match": "0.25  33.", "use_target": True},
}

SCENARIO_BASE = {
    "Vs30": 1000,
    "rake": 90,
    "dip": 30,
    "Rx": -1,
    "Ry0": 0,
}

EVENT_PARAMS = {
    "first_test": {"Epi": 10, "depth": 12,  "mag": 5.6, "depthBT": 10,  "magBT": 5.6},
}


# ── Helpers ───────────────────────────────────────────────────

def _load_selection(path):
    """Load GMPE list per event from a JSON selection file.

    File format: [shortcut, fullname] or plain string (backward compat).
    In-memory: {event: [(fullname, shortcut), …], …} or None on failure.
    """
    if not os.path.exists(path):
        print(f"  ⚠ Selection file '{path}' not found.")
        print(f"     Run 'src/GMPE_selection.py' first to create it.")
        return None
    with open(path) as f:
        raw = json.load(f)
    result = {}
    for ev, items in raw.items():
        # items: string (old) → (it, it); list [shortcut, fullname] → (fullname, shortcut)
        result[ev] = [(it, it) if isinstance(it, str) else (it[1], it[0]) for it in items]
    print(f"  📂 Loaded GMPE selection from '{path}'")
    for ev, items in result.items():
        print(f"       {ev}: {len(items)} GMPEs")
    return result


def _load_all_gmpe_names():
    """Read all GMPE names from the catalogue CSV.

    Used by --all mode. Returns [name, …].
    """
    path = "gmpe_catalogue.csv"
    if not os.path.exists(path):
        print(f"  ⚠ Catalogue '{path}' not found.")
        return []
    names = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            names.append(row["GMPE"])
    return names


# ═══════════════════════════════════════════════════════════════
#  Main
# ═══════════════════════════════════════════════════════════════

_SEL_FILE = next((sys.argv[i+1] for i, a in enumerate(sys.argv)
                  if a == "--selection-file"), SELECTION_FILE)

selection = _load_selection(_SEL_FILE)
if selection is None:
    sys.exit(1)

count = 0

for event in EVENTS:
    gmpe_list = selection.get(event, [])
    if not gmpe_list:
        print(f"  ⚠ [{event}] No GMPEs in selection, skipping.")
        continue

    print(f"\n── {event} — {len(gmpe_list)} GMPEs ──")
    # Print as a ready-to-copy Python list
    print(f'# Paste into SCENARIO_GMPES["{event}"] = [')
    for name, code in gmpe_list:
        print(f'    ("{name}", "{code}"),')
    print("]")
    print()

    for gmpe_name, gmpe_code in gmpe_list:
        suffix = f"_{event}_{gmpe_code}"

        config = {
            "_comment": f"Config for {event} / {gmpe_name} ({gmpe_code})",
            "SUFFIX": suffix,
            "NUM_FILES": 10,
            "NUM_RUNS": 4,
            "TARGET_FILE": f"target{suffix}.tgt",
            "RUN_CONFIG": RUN_CONFIG,
            "FIXED_HEADER": FIXED_HEADER,
            "SCENARIO": {
                "events": {
                    event: {
                        **EVENT_PARAMS[event],
                        "GMPElist": [gmpe_name],
                        "GMPE_CODE": gmpe_code,
                    }
                },
                **SCENARIO_BASE,
            },
        }

        filename = f"config_{event}_{gmpe_code}.json"
        filepath = os.path.join(OUTPUT_DIR, filename)
        with open(filepath, "w") as f:
            json.dump(config, f, indent=2)

        count += 1
        print(f"  ✓ {filename}")

print(f"\n✅ Generated {count} config files in '{OUTPUT_DIR}/'.")




# ═══════════════════════════════════════════════════════════════
#  --all   single config with SELECTED GMPEs (for compute_all_targetspectra.py)
# ═══════════════════════════════════════════════════════════════
if "--all" in sys.argv or "-a" in sys.argv:
    # Use the already-loaded selection (gmpe_selection.json) — not the full catalogue
    all_gmpe_names = []
    for ev in EVENTS:
        for name, code in selection.get(ev, []):
            if name not in all_gmpe_names:
                all_gmpe_names.append(name)
    if not all_gmpe_names:
        print("  ⚠ Selection is empty — run GMPE_selection.py first.")
        sys.exit(1)

    # Build a shortcut map for all selected GMPEs
    gmpe_code_map = {}
    for ev in EVENTS:
        for name, code in selection.get(ev, []):
            if name not in gmpe_code_map:
                gmpe_code_map[name] = code

    config_all = {
        "_comment": "Selected GMPEs from gmpe_selection.json — for compute_all_targetspectra.py",
        "GMPE_CODE_MAP": gmpe_code_map,
        "SCENARIO": {
            "events": {
                event: {
                    **EVENT_PARAMS[event],
                    "GMPElist": all_gmpe_names,
                }
                for event in EVENTS
            },
            **SCENARIO_BASE,
        },
    }

    filename_all = "config_all_GMPE.json"
    filepath_all = os.path.join(OUTPUT_DIR, filename_all)
    with open(filepath_all, "w") as f:
        json.dump(config_all, f, indent=2)

    print(f"  ✓ {filename_all}  (all events, {len(all_gmpe_names)} selected GMPEs)")
    print(f"\n💡 Run with: python compute_all_targetspectra.py {filepath_all}")
