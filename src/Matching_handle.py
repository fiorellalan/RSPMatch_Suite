"""
Matching_handle.py
=======================
Master workflow manager for spectral matching with rspm09.

Usage:
  python Matching_handle.py <config.json> [option] [-n N | --all]
  python Matching_handle.py --help

Options:
  runfile    Generate RUN1–RUN4 _FXXX.inp files (default)
  batch      Generate Input_FXXX batch files for rspm09
  rspm       Launch rspm09 for all Input_FXXX batch files
  visualize  Launch Visualize.py for all Input_FXXX batch files
  all        Generate RUN + batch, then run rspm09 + visualize per file
  help       Show this help message

Global options:
  -n N, --num-files N
             Process only the first N accelerograms (F001…FN), overriding
             NUM_FILES of the config for every step (runfile, batch, rspm,
             visualize, all).
  --all      Process every seed accelerogram (fileNNN_*.acc) present in
             Input<SUFFIX>, whatever NUM_FILES says.  Same as -n all.

Examples:
  python Matching_handle.py configs/config_Essex_Conv_Bi17.json runfile --all
  python Matching_handle.py configs/config_Essex_Conv_Bi17.json all --all

Each RUN applies spectral matching with different parameters (iterations,
scale factor, tolerance, frequency range). Files are written into Input/
and consumed by launch.sh or rspm09 directly.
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

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys


def num_files_arg(value: str):
    """Parse -n/--num-files: a positive integer, or 'all'."""
    v = value.strip().lower()
    if v in ("all", "auto"):
        return "all"
    try:
        n = int(v)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"invalid value '{value}': expected a positive integer or 'all'")
    if n < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return n


# ---------- configuration ----------
parser = argparse.ArgumentParser(
    description="Master workflow manager for spectral matching with rspm09."
)
parser.add_argument("config", nargs="?",
                    help="Path to project config JSON file (required)")
parser.add_argument("option", nargs="?", default="runfile",
                    choices=["runfile", "batch", "rspm", "visualize", "all", "help"],
                    help="Workflow step to execute (default: runfile)")
parser.add_argument("-n", "--num-files", type=num_files_arg, default=None,
                    metavar="N|all",
                    help="Number of accelerograms to process (overrides "
                         "NUM_FILES of the config); 'all' processes every "
                         "seed found in Input<SUFFIX>")
parser.add_argument("--all", dest="all_files", action="store_true",
                    help="Process every seed accelerogram present in "
                         "Input<SUFFIX> (same as -n all)")

args = parser.parse_args()

# config is required — if missing or looks like a command name, show error
if not args.config or args.config in ("runfile", "batch", "rspm", "visualize", "all", "help"):
    parser.print_help()
    print("\n❌ Error: config.json path is required as the first argument.")
    sys.exit(1)

CONFIG_FILE = args.config

HEADER = """{iterations:<24}\\maximum no. of iterations
{tolerance:<24}\\tolerance for maximum mismatch (in fraction of target)
{convergence_damping:<24}\\convergence damping
{model:<24}\\model (1, 6 or 7)
{alpha_model:<24}\\alpha model, a1, a2, f1, f2 (not used for models 1 or 7)
{scale_flag:<24}\\scale falg, scale period to PGA  (=0 no, =1 yes, =2 yes but once)
{interpolate:<24}\\interpolate to 1/dtFlag of the input time step
{min_eigenvalue:<24}\\minimum eigenvalue
{group_size:<24}\\group size
{max_freq:<24}\\max freq
{fband:<24}\\fBand, nPole (deactivated for model 7)
{mod_pga:<24}\\Mod PGA (1=yes) (deactivated for model 7)
{randomize:<24}\\randomize target? (iSeed, ranFactor)
{freq_match:<24}\\freqMatch
{baseline:<24}\\baseline cor flag (1=yes) (deactivated for model 7)
{scale_factor:<24}\\scale factor
"""


def load_config(path: str = CONFIG_FILE) -> dict:
    """Load configuration from a JSON file."""
    if not os.path.exists(path):
        print(f"❌ Config file '{path}' not found.")
        sys.exit(1)
    with open(path, "r") as f:
        cfg = json.load(f)

    # Convert RUN_CONFIG string keys to int
    cfg["RUN_CONFIG"] = {int(k): v for k, v in cfg["RUN_CONFIG"].items()}
    return cfg


# Load configuration
CONFIG = load_config()

# Derive input/output directories from the suffix (inside BASE_DIR)
SUFFIX = CONFIG["SUFFIX"]
BASE_DIR = CONFIG.get("BASE_DIR", ".")
INPUT_DIR = os.path.join(BASE_DIR, f"Input{SUFFIX}")
OUTPUT_DIR = os.path.join(BASE_DIR, f"Output{SUFFIX}")
NUM_RUNS = CONFIG["NUM_RUNS"]
RUN_CONFIG = CONFIG["RUN_CONFIG"]
FIXED_HEADER = CONFIG["FIXED_HEADER"]
TARGET_FILE = CONFIG.get("TARGET_FILE", f"target{SUFFIX}.tgt")

_SEED_RE = re.compile(r"^file(\d+)")
_seed_cache = None


def seed_sort_key(name: str):
    """Sort key: seeds by numeric file number, anything else last."""
    m = _SEED_RE.match(name)
    return (int(m.group(1)), name) if m else (10 ** 9, name)


def list_seeds() -> list:
    """Seed accelerograms (fileNNN_*.acc) available in INPUT_DIR.

    Sorted by numeric file number, with duplicates of the same number
    removed (first occurrence wins).  The result is cached because
    make_footer() consults it once per RUN and per accelerogram.
    """
    global _seed_cache
    if _seed_cache is not None:
        return _seed_cache

    seeds, seen = [], set()
    if os.path.isdir(INPUT_DIR):
        names = [f for f in os.listdir(INPUT_DIR)
                 if f.startswith("file") and f.endswith(".acc")]
        for name in sorted(names, key=seed_sort_key):
            m = _SEED_RE.match(name)
            num = int(m.group(1)) if m else None
            if num in seen:
                continue
            seen.add(num)
            seeds.append(name)

    _seed_cache = seeds
    return seeds


# ---------- number of accelerograms ----------
# Priority: --all / -n all  >  -n N  >  NUM_FILES of the config
NUM_FILES = CONFIG["NUM_FILES"]

if args.all_files and isinstance(args.num_files, int):
    print("❌ Error: --all and --num-files N are mutually exclusive.")
    sys.exit(1)

if args.all_files or args.num_files == "all":
    n_seeds = len(list_seeds())
    if n_seeds == 0:
        print(f"❌ Error: --all requested, but no seed accelerogram "
              f"(file*.acc) found in '{INPUT_DIR}/'.")
        sys.exit(1)
    print(f"ℹ NUM_FILES = {n_seeds} (all seeds in '{INPUT_DIR}/'; "
          f"config value is {CONFIG['NUM_FILES']})")
    NUM_FILES = n_seeds
elif isinstance(args.num_files, int):
    print(f"ℹ NUM_FILES = {args.num_files} (command line; config value is "
          f"{CONFIG['NUM_FILES']})")
    NUM_FILES = args.num_files
    n_seeds = len(list_seeds())
    if n_seeds and NUM_FILES > n_seeds:
        print(f"  ⚠ '{INPUT_DIR}/' holds only {n_seeds} seeds — "
              f"F{n_seeds + 1:03d}…F{NUM_FILES:03d} will fall back to "
              f"'fileNNN.acc' names.")


# ---------- interpreter resolution ----------
_ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_REQUIRED_MODULES = "numpy, scipy, matplotlib"


def resolve_python() -> str:
    """Return a Python interpreter that can import numpy/scipy/matplotlib.

    Visualize.py needs the scientific stack, so blindly using the repo-local
    .venv is unsafe (it may be empty or only hold tooling).  Candidates are
    tested in order and the first one that can import the required modules
    is returned:

        1. $GWM_PYTHON           (explicit override)
        2. .venv/bin/python      (repo virtualenv, if it has the stack)
        3. sys.executable        (interpreter running this script)
        4. python3 on PATH
    """
    candidates = []
    env_py = os.environ.get("GWM_PYTHON")
    if env_py:
        candidates.append(env_py)
    candidates.append(os.path.join(_ROOT_DIR, ".venv", "bin", "python"))
    candidates.append(sys.executable)
    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        candidates.append(os.path.join(conda_prefix, "bin", "python"))
    candidates.append(os.path.expanduser("~/anaconda3/bin/python"))
    candidates.append(os.path.expanduser("~/miniconda3/bin/python"))
    candidates.append(shutil.which("python3") or "python3")

    checked = []
    for py in candidates:
        if not py or py in checked:
            continue
        # Absolute/relative path candidates must exist on disk
        if os.path.sep in py and not os.path.exists(py):
            continue
        checked.append(py)
        try:
            rc = subprocess.run(
                [py, "-c", f"import {_REQUIRED_MODULES}"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            ).returncode
        except OSError:
            continue
        if rc == 0:
            return py

    print("  ⚠ No Python with numpy/scipy/matplotlib found "
          f"(checked: {', '.join(checked)})")
    print("    → install them, or set GWM_PYTHON=/path/to/python")
    return sys.executable or "python3"


def make_header(run: int, fnum: int) -> str:
    """Build the 16-line header for a given run and file number."""
    cfg = RUN_CONFIG[run]

    # Determine tolerance
    if run == 1 and fnum == 1:
        tolerance = cfg["tolerance_f001"]
    else:
        tolerance = cfg["tolerance_default"]

    params = {
        **FIXED_HEADER,
        "iterations": cfg["iterations"],
        "tolerance": tolerance,
        "scale_flag": cfg["scale_flag"],
        "freq_match": cfg["freq_match"],
        "scale_factor": cfg["scale_factor"],
    }
    return HEADER.format(**params)


def make_footer(run: int, fnum: int) -> str:
    """Build the footer (target + input/output paths).

    Paths are resolved from INPUT_DIR and OUTPUT_DIR in the config.

    For RUN1, the input acc comes from the Nth seed found in INPUT_DIR
    (see list_seeds(): file*.acc sorted by number, one per file number).

    For RUNx (x>1), the input acc comes from the previous run's output:
      OUTPUT_DIR/RUN{x-1}_F{xxx}.acc
    """
    cfg = RUN_CONFIG[run]
    lines = []

    if cfg["use_target"]:
        lines.append(f"{INPUT_DIR}/{TARGET_FILE}")

    # input accelerogram: RUN1 uses Nth seed, RUNx>1 uses previous run output
    if run == 1:
        seeds = list_seeds()
        if fnum <= len(seeds):
            lines.append(f"{INPUT_DIR}/{seeds[fnum - 1]}")
        else:
            # Fallback: try the simple name (fileXXX.acc)
            lines.append(f"{INPUT_DIR}/file{fnum:03d}.acc")
    else:
        lines.append(f"{OUTPUT_DIR}/RUN{run-1}{SUFFIX}_F{fnum:03d}.acc")

    # output paths
    lines.append(f"{OUTPUT_DIR}/RUN{run}{SUFFIX}_F{fnum:03d}.acc")
    lines.append(f"{OUTPUT_DIR}/RUN{run}{SUFFIX}_F{fnum:03d}.rsp")
    lines.append(f"{OUTPUT_DIR}/RUN{run}{SUFFIX}_F{fnum:03d}.unm")

    return "\n".join(lines)


def generate_run():
    """Generate all RUN1–RUN4 _FXXX.inp files in Input/."""
    os.makedirs(INPUT_DIR, exist_ok=True)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    total = 0
    for run in range(1, NUM_RUNS + 1):
        for fnum in range(1, NUM_FILES + 1):
            filename = f"RUN{run}{SUFFIX}_F{fnum:03d}.inp"
            filepath = os.path.join(INPUT_DIR, filename)

            content = make_header(run, fnum) + make_footer(run, fnum) + "\n"

            with open(filepath, "w") as f:
                f.write(content)

            total += 1
            print(f"  ✓ {filename}")

    print(f"✅ Generated {total} files in '{INPUT_DIR}/'.")


def generate_batch_files():
    """Generate Input_FXXX batch files (one per F-number).

    Each Input_FXXX file contains:
      <NUM_RUNS>
      Input/RUN1_FXXX.inp
      Input/RUN2_FXXX.inp
      ...

    These are the files consumed by rspm09 (see launch.sh).
    """
    os.makedirs(BASE_DIR, exist_ok=True)
    total = 0
    for fnum in range(1, NUM_FILES + 1):
        filename = f"Input_F{fnum:03d}"
        filepath = os.path.join(BASE_DIR, filename)
        lines = [str(NUM_RUNS)]
        for run in range(1, NUM_RUNS + 1):
            lines.append(f"{INPUT_DIR}/RUN{run}{SUFFIX}_F{fnum:03d}.inp")

        with open(filepath, "w") as f:
            f.write("\n".join(lines) + "\n")

        total += 1
        print(f"  ✓ {filename}")

    print(f"✅ Generated {total} batch files in '{BASE_DIR}/'.")


def run_rspm09():
    """Launch rspm09 for each Input_FXXX batch file.

    rspm09 reads the batch file path from stdin (pipe).
    """
    _script_dir = os.path.dirname(os.path.abspath(__file__))
    _root_dir = os.path.dirname(_script_dir)
    # rspm09 lives in the src/ subdirectory
    rspm = os.path.join(_root_dir, "src", "rspm09")
    if not os.path.exists(rspm):
        # fallback: check CWD
        rspm = "./rspm09"
        if not os.path.exists(rspm):
            print(f"❌ rspm09 not found at '{rspm}'")
            return

    total = 0
    for fnum in range(1, NUM_FILES + 1):
        batch_file = f"Input_F{fnum:03d}"
        batch_path = os.path.join(BASE_DIR, batch_file)
        if not os.path.exists(batch_path):
            print(f"  \u26a0 {batch_file} not found, skipping")
            continue

        print(f"\n--- Processing {batch_file} (F{fnum:03d}) ---")
        exit_code = os.system(f"echo '{batch_path}' | {rspm}")
        if exit_code != 0:
            print(f"  ⚠ {batch_file} finished with exit code {exit_code}")
        else:
            print(f"  ✓ {batch_file} done")
        total += 1

    print(f"\n✅ Processed {total} batch files with rspm09.")


def run_visualize():
    """Launch Visualize.py for each Input_FXXX batch file.

    Visualize.py takes the batch file path as a command-line argument
    and generates PDF plots (response spectra, accelerograms, Stockwell).
    """
    _script_dir = os.path.dirname(os.path.abspath(__file__))
    _root_dir = os.path.dirname(_script_dir)  # one level up from src/
    visualize = os.path.join(_script_dir, "Visualize.py")
    if not os.path.exists(visualize):
        print(f"❌ Visualize.py not found at {visualize}")
        return
    _py = resolve_python()

    total = 0
    for fnum in range(1, NUM_FILES + 1):
        batch_file = f"Input_F{fnum:03d}"
        batch_path = os.path.join(BASE_DIR, batch_file)
        if not os.path.exists(batch_path):
            print(f"  \u26a0 {batch_file} not found, skipping")
            continue

        print(f"\n--- Visualizing {batch_file} (F{fnum:03d}) ---")
        exit_code = os.system(
            f"{shlex.quote(_py)} {shlex.quote(visualize)} "
            f"{shlex.quote(batch_path)} {shlex.quote(SUFFIX)}"
        )
        if exit_code != 0:
            print(f"  ⚠ {batch_file} finished with exit code {exit_code}")
        else:
            print(f"  ✓ {batch_file} done")
        total += 1

    print(f"\n✅ Visualized {total} batch files.")


def run_rspm09_and_visualize():
    """Run rspm09 then Visualize.py for each Input_FXXX file.

    Processes one F-number at a time: runs rspm09, then immediately
    launches Visualize.py on the same batch file before moving to the next.
    """
    _script_dir = os.path.dirname(os.path.abspath(__file__))
    _root_dir = os.path.dirname(_script_dir)
    # rspm09 lives in the src/ subdirectory
    rspm = os.path.join(_root_dir, "src", "rspm09")
    visualize = os.path.join(_script_dir, "Visualize.py")
    _py = resolve_python()

    if not os.path.exists(rspm):
        print(f"❌ rspm09 not found at '{rspm}'")
        return
    if not os.path.exists(visualize):
        print(f"❌ {visualize} not found")
        return

    total = 0
    for fnum in range(1, NUM_FILES + 1):
        batch_file = f"Input_F{fnum:03d}"
        batch_path = os.path.join(BASE_DIR, batch_file)
        if not os.path.exists(batch_path):
            print(f"  \u26a0 {batch_file} not found, skipping")
            continue

        print(f"\n{'='*60}")
        print(f"  F{fnum:03d} \u2014 rspm09")
        print(f"{'='*60}")
        exit_code = os.system(f"echo '{batch_path}' | {rspm}")
        if exit_code != 0:
            print(f"  ⚠ rspm09 on {batch_file} exited with code {exit_code}")
        else:
            print(f"  ✓ rspm09 on {batch_file} done")

        print(f"\n  F{fnum:03d} — Visualize")
        exit_code = os.system(
            f"{shlex.quote(_py)} {shlex.quote(visualize)} "
            f"{shlex.quote(batch_path)} {shlex.quote(SUFFIX)}"
        )
        if exit_code != 0:
            print(f"  ⚠ Visualize on {batch_file} exited with code {exit_code}")
        else:
            print(f"  ✓ Visualize on {batch_file} done")

        total += 1

    print(f"\n✅ Processed and visualized {total} batch files.")


def print_usage():
    parser.print_help()


if __name__ == "__main__":
    option = args.option

    if option == "help":
        print_usage()
    elif option == "runfile":
        generate_run()
    elif option == "batch":
        generate_batch_files()
    elif option == "rspm":
        run_rspm09()
    elif option == "visualize":
        run_visualize()
    elif option == "all":
        print("=== Step 1: Generating RUN  input files ===")
        generate_run()
        print()
        print("=== Step 2: Generating batch files ===")
        generate_batch_files()
        print()
        print("=== Step 3: Running rspm09 + Visualize per file ===")
        run_rspm09_and_visualize()
    else:
        print(f"Unknown option: {option}")
        print_usage()
        sys.exit(1)
