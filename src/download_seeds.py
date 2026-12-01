#!/usr/bin/env python3
"""
download_seeds.py — Download seed accelerograms from ESM database,
compute their response spectra, and select the best matches to a GMPE target.

Waveform Research & Selection Criteria (explicit)
=================================================

The search for suitable seed accelerograms follows a multi-stage pipeline,
with explicit criteria at each stage:

1. SCENARIO DEFINITION (from config JSON)
   ---------------------------------------
   - Magnitude (Mw)           → from SCENARIO event
   - Depth (km)               → from SCENARIO event
   - Epicentral distance (km) → from SCENARIO event
   - Vs30 (m/s)               → from SCENARIO
   - Rake angle (°)           → from SCENARIO (used only by
                                --style-of-faulting auto; the faulting
                                criterion is NOT applied by default)

2. ESM FLATFILE QUERY CRITERIA (web service)
   -----------------------------------------
   Primary filters (API call):
     - Magnitude window:        M_target ± mag_range  [tiered: ±0.5 → ±1.5]
     - Epicentral distance:     Epi_target ± (hyp_tol + depth)  [loose pre-filter]
     - Event depth:             depth_target + depth_offset  [asymmetric: -5/+10 km]
     - Vs30 window:             Vs30_target ± vs30_range  [tiered: ±200 → ±500 → None]
     - Quality class:           "BEST,GOOD"  (excludes poor-quality records)
     - Processing type:         "MP"  (manually processed waveforms only)

   Style of faulting is NOT applied by default: no `style-of-faulting`
   parameter is sent to ESM, so records of any focal mechanism are accepted.
   It can be enabled explicitly with ``--style-of-faulting``, which accepts
   an ESM code (``SS``, ``NF``, ``TF`` or a comma combination) or ``auto``
   to derive it from the scenario rake angle.

   Secondary filters (client-side, after API response):
     - Moment magnitude:        records whose `mw` is blank/invalid are
                                DISCARDED (they are never replaced by the
                                target magnitude).  ESM applies
                                min-magnitude / max-magnitude to its own
                                preferred magnitude, NOT to `mw`, so with
                                --strict-mw the tier magnitude window is
                                enforced client-side on `mw` as well.
     - Hypocentral distance:    |R_hyp_record − R_hyp_scenario| ≤ hyp_tolerance
                                [tiered: 10 → 20 → 30 km]

3. TIERED BROADENING STRATEGY
   --------------------------
   If fewer than min_seeds (~50 waveform files) are found, the search
   broadens progressively through 5 tiers. If after all tiers there still
   are not enough records, a warning is printed and the search continues
   with whatever was found (rather than failing).

     Tier 0 (Initial):    mag_range=±0.5, depth=(-5,+10), hyp_tol=10km, vs30_range=±200
     Tier 1 (Vs30 widen): mag_range=±0.5, depth=(-5,+10), hyp_tol=10km, vs30_range=±500
     Tier 2 (Vs30 drop):  mag_range=±0.5, depth=(-5,+10), hyp_tol=10km, vs30_range=None
     Tier 3 (Hyp):        mag_range=±0.5, depth=(-5,+10), hyp_tol=20km, vs30_range=None
     Tier 4 (Mag):        mag_range=±1.0, depth=(-5,+10), hyp_tol=30km, vs30_range=None

   CONDITIONAL EXTREME TIER (executed ONLY under an explicit condition):
     Tier 5 (Extreme):    mag_range=±2.0, depth=(-5,+10), hyp_tol=30km, vs30_range=None
                          ⚠ Applied ONLY and IF ONLY the number of retrieved
                            waveforms is lower than 10 (i.e. fewer than
                            5 station pairs).  Otherwise it is never used.

   Each broadening step prints an alert so the user is aware of the relaxation.
   If after all applicable tiers the minimum is still not met, a warning is
   printed and the program continues with the waveforms that were found
   (no hard exit).

4. RECORD SELECTION & SORTING (before download)
   --------------------------------------------
   After collecting all matching records from ESM, records are sorted by a
   COMPOSITE PROXIMITY SCORE:
       sort_key = |M_record − M_target| + |R_hyp_record − R_hyp_scenario| / 50.0
   The top (max_seeds × 2) records are selected for download.
   This prioritises records closest to the target scenario in magnitude-distance space.

   PER-EVENT DIVERSITY CAP (criterion):
     - At most 3 station records may be used per event
       (= 6 waveform files, since each record yields HNN + HNE).
       Configurable with --max-per-event.
     - RELAXED exactly like the Tier-4 magnitude widening: the cap is
       enforced only while the tight search (Tiers 0–3, mag ±0.5) already
       returns >= min_seeds records.  If the magnitude window had to be
       widened to ±1.0 (Tier 4) or ±2.0 (Tier 5), the cap is dropped.

5. WAVEFORM DOWNLOAD CRITERIA
   ---------------------------
   - Source:    ESM event-data service (DYNA ASCII format, ZIP)
   - Channels:  horizontal components only (HNN = NS, HNE = EW)
   - Vertical:  SKIPPED (HNZ / UD / Z components are discarded)
   - Format:    Converted from DYNA → PEER .acc format (units: g)
   - Archive:   Original DYNA files saved to Seed/{scenario_name}/

5b. OPTIONAL SEED TRIMMING (--cut-seed)
   -------------------------------------
   When ``--cut-seed`` is given, every downloaded record is pre-processed
   BEFORE scoring and before being written as seed:
     - Arias intensity  IA(t) = (π/2g) ∫ a² dt  is computed on both
       horizontal components (a in cm/s²);
     - the strong-motion window spans from ``--arias-low`` % (default 0.1)
       to ``--arias-high`` % (default 99) of the final IA, widened by
       ``--cut-margin-pre`` seconds before (default 6 s) and
       ``--cut-margin-post`` seconds after (default 3 s), each clipped to the
       record when the requested margin is not available;
     - the window is common to NS and EW (union of the two component
       ranges) and both are then baseline-corrected with
       ``signal_analysis.mytools.baseline()``;
     - the shortened/corrected components replace the raw ones, so the
       RotD50 scoring and the saved fileNNN_*.acc use them;
     - one PNG per station pair (NS/EW columns × acc/vel/disp rows) overlays
       the original and the cut signal in Figures{SUFFIX}/SeedCut/.

6. ROTD50 SPECTRUM COMPUTATION
   -----------------------------
   For each station with both HNN and HNE components:
     - RotD50 computed via signal_analysis.mytools.rotresp()  (1° rotations, 0-179°)
     - Frequency range:  0.5 – 33.0 Hz  (FREQ_MIN – FREQ_MAX)
     - Damping:          5%
    Individual component SAs (NS, EW) are also computed for reference.

7. SPECTRAL MATCH SCORING (ranking against GMPE target)
   -----------------------------------------------------
   Each candidate's RotD50 spectrum is compared to the GMPE target using
   WEIGHTED MEAN SQUARED PERCENTAGE ERROR (MSPE).

   The spectrum is first normalised to the target's mean amplitude, so the
   score measures SHAPE agreement independently of absolute level:

       α = mean(SA_target) / mean(SA_rotd50)      [over the valid band]

       MSPE_amp = weighted_average( ((α·SA_rotd50 − SA_target) / SA_target)² ) × 100%

   Valid band:  0.5 ≤ f ≤ 33.0 Hz  AND  SA_target > 0
   Weights depend on frequency band:
     - [1.0, 10.0] Hz band:  weight = 3.0  (engineering-importance band)
     - Outside this band:     weight = 1.0

   Final SCORE = max(0, 100 − MSPE_amp)   (100 = perfect match)

   The saved .acc files are themselves scaled by α, so their mean
   amplitude level matches the target spectrum.

8. CANDIDATE CAP + TOP-N SELECTION (final output)
   ----------------------------------------------
   - Candidate pool capped to max_pairs station pairs CLOSEST to the
     target in magnitude–distance space:
         proximity = |M_pair − M_target| + |R_hyp_pair − R_hyp_target| / 50
     with a deterministic (event, station) tie-break.
     Pairs without a usable Mw are discarded and never enter the pool.
   - Those capped pairs are then sorted by ascending amplitude-matched
     MSPE (shape only); .acc files are amplitude-scaled by
     α = mean(Target)/mean(RotD50) so the average level matches the target
   - Top N kept:  min(max_pairs, len(scored_pairs))
     where max_pairs = max_seeds // 2,  min_pairs = ceil(min_seeds / 2)
   - Default: 25–30 station pairs → 50–60 waveform files (max_seeds = 60)
   - Saved as file{NNN}_{STATION}_{CHANNEL}.acc in Seed/{scenario}_{gmpe}/

Workflow steps:
  1. Parse config file (scenario: mag, depth, distance, Vs30, rake)
  2. Query ESM flatfile web service for matching processed records
  3. If < min_seeds records found, progressively broaden search (with alerts);
     if still insufficient, warn and continue with what is available
  4. Download processed waveforms from ESM event-data service (DYNA ASCII)
  5. Convert DYNA → PEER .acc format, preserving component info
  5b. (optional --cut-seed) trim each record to the Arias --arias-low…
     --arias-high window (+ --cut-margin-pre / --cut-margin-post seconds)
     and baseline-correct it; the shortened/corrected record is the seed
  5c. (optional --picker-cut, standalone) run the Anthony Lomax
     FilterPicker5 C picker (ctypes) on every horizontal component of the
     Seed/*/*.ASC records, cut around its picks (−pre … +post) and write
     PEER .acc files, figures and picker_cut_windows.csv
  6. Compute RotD50 response spectrum for each station pair
  7. Compare RotD50 with GMPE target spectrum → weighted, amplitude-matched
     MSPE ranking (Score = max(0, 100 − MSPE_amp))
  8. Select the top station pairs, save to Seed/{scenario}_{gmpe}/

Usage:
  python download_seeds.py <config.json>                 # normal run
  python download_seeds.py <config.json> --dry-run        # preview only
  python download_seeds.py <config.json> --plot           # with comparison figure
  python download_seeds.py <config.json> --min-seeds 30   # custom minimum
  python download_seeds.py <config.json> --strict-mw      # enforce the tier
                                                          # Mw window on `mw`
                                                          # client-side
  python download_seeds.py <config.json> \
         --style-of-faulting auto        # opt-in focal-mechanism filter
                                         # (default: not applied)
  python download_seeds.py <config.json> --cut-seed
                                         # trim every seed to its Arias
                                         # window + baseline correction
  python download_seeds.py <config.json> --cut-seed \
         --arias-low 0.5 --arias-high 99.5 \
         --cut-margin-pre 6 --cut-margin-post 3
                                         # custom Arias bounds / margins
                                         # (defaults: 6 s before, 3 s after)
  python download_seeds.py <config.json> --cut-seed \
         --cut-seed-method picker
                                         # window from the Lomax
                                         # FilterPicker5 C picker (ctypes)
  python download_seeds.py --picker-cut   # standalone: read Seed/*/*.ASC,
                                         # pick each HNN/HNE, write cut
                                         # .acc + figures + a CSV table
                                         # (no config, no network)

Requires: numpy, scipy, requests
Optional: matplotlib (for --plot and the --cut-seed figures)

Code layout
===========
The script is organised as a pipeline of small stage functions, each doing
one job and sharing only the :class:`RunContext` (inputs + accumulated
results).  ``main()`` is a thin orchestrator:

  pure helpers      units_to_g_factor, is_moment_magnitude_field,
                    frequency_weights, interpolate_to_target,
                    compute_amplitude_matched_mspe,
                    compute_response_spectrum, compute_rotd50
  I/O helpers       read_peer_acc/write_peer_acc, read_target_spectrum,
                    write_tgt_spectrum, write_metadata_csv, print_summary
  ESM access        query_esm_flatfile, download_esm_waveform,
                    parse_dyna_ascii, convert_esm_zip_to_peer
  search policy     build_tiers, build_extreme_tier, params_from_tier,
                    format_params_short, cap_per_event
  stages            parse_args -> build_run_context -> [run_local_mode]
                    -> search_esm -> select_records -> [print_dry_run]
                    -> acquire_waveforms -> [cut_seeds]
                    -> plot_magnitude_distance
                    -> select_pairs -> score_pairs -> save_outputs
                    -> save_rot50_spectra -> write_selection_report
                    -> write_spectra_pdf -> plot_comparison
  C picker          run_c_picker, picker_cut_window, parse_seed_asc,
                    plot_picker_cut, picker_cut_seeds (--picker-cut)
  orchestration     main()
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
import ctypes
import csv
import io
import json
import math
import os
import shutil
import ssl
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import Any, Dict, List, Optional

import numpy as np

import signal_analysis
_sa_tool = signal_analysis.mytools()

try:
    import requests
except ImportError:
    # Fallback to urllib for download function if requests not available
    requests = None

try:
    import pyrotd
except ImportError:
    # pyrotd is required for RotD50 computation and C-accelerated
    # response spectra; signal_analysis.mytools.rotresp() also needs it.
    pyrotd = None
    print("  ⚠ pyrotd not installed — install with: pip install pyrotd")

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
MIN_SEEDS = 50
# Hard cap: 30 station pairs = 60 waveform files (HNN + HNE per pair).
MAX_SEEDS = 60
# Conditional extreme tier: applied ONLY when the number of retrieved
# waveforms is lower than this threshold (i.e. fewer than 5 station pairs).
LOW_COUNT_WAVEFORM_THRESHOLD = 10
EXTREME_MAG_RANGE = 2.0   # magnitude widening (±) for the conditional tier

# Per-event diversity criterion: at most MAX_RECORDS_PER_EVENT station
# records from the same event may be used (= MAX_CHANNELS_PER_EVENT waveform
# files, since each record contributes an HNN + HNE horizontal component).
# Default 3 (6 files); override per run with --max-per-event.
# The criterion is RELAXED exactly like the Tier-4 magnitude widening: it is
# enforced only while the tight search (Tiers 0–3, mag_range = ±0.5) already
# returns >= min_seeds records.  As soon as the magnitude window has to be
# widened (Tier 4 ±1.0 / Tier 5 ±2.0), the cap is dropped.
MAX_RECORDS_PER_EVENT = 3
MAX_CHANNELS_PER_EVENT = MAX_RECORDS_PER_EVENT * 2   # 6 files (HNN + HNE)
TIGHT_MAG_RANGE = 0.5     # mag_range used by Tiers 0–3 (magnitude NOT relaxed)
ESM_FLATFILE_URL = "https://esm-db.eu/esmws/flatfile/1/query"
ESM_EVENTDATA_URL = "https://esm-db.eu/esmws/eventdata/1/query"
FREQ_MIN = 0.5   # Hz — minimum frequency for MAPE comparison
FREQ_MAX = 33.0  # Hz — maximum frequency for MAPE comparison
DEFAULT_TOKEN_PATH = os.path.expanduser("~/.esmtoken")

# Frequency weighting for score computation — higher weight = more importance
FREQ_WEIGHT_HIGH = 3.0   # multiplier for the [1, 10] Hz band
FREQ_WEIGHT_LOW  = 1.0   # multiplier outside that band
FREQ_BAND_LOW    = 1.0   # Hz — lower bound of important band
FREQ_BAND_HIGH   = 10.0  # Hz — upper bound of important band

# HTTP download robustness (low-risk): reuses one connection and retries only
# transient failures.  It does NOT change which records are requested, the
# download grouping, or any filtering/selection logic.
DOWNLOAD_MAX_ATTEMPTS = 3          # total attempts per ESM request
DOWNLOAD_BACKOFF_BASE = 2.0        # seconds; doubles after each failed attempt
DOWNLOAD_RETRY_STATUS = {429, 500, 502, 503, 504}


def units_to_g_factor(units):
    """Divisor that converts the declared ``UNITS`` value to g.

    The DYNA header of every ESM waveform states its unit explicitly, e.g.
    ``UNITS: cm/s^2``.  The rule is simply: if the unit is not g, convert it.
    The comparison is made on the whole normalised string (``cm/s^2`` →
    ``cm/s2``), so there is no substring ambiguity between cm/s² and m/s².

    Parameters
    ----------
    units : str
        Content of the ``UNITS`` field of the DYNA header.

    Returns
    -------
    float
        Divisor to apply to the samples: 980.665 for gal (cm/s²), 9.80665 for
        m/s², 1.0 when the data are already in g (or when no unit is declared).
    """
    u = (units or "").strip().lower().replace("^", "").replace("\u00b2", "2").replace(" ", "")
    if u in ("", "g"):
        return 1.0              # already in g (or nothing declared)
    if u in ("gal", "cm/s2", "cm/s/s"):
        return 980.665          # 1 g = 980.665 gal
    if u in ("m/s2", "m/s/s"):
        return 9.80665          # 1 g = 9.80665 m/s²
    print(f"  ⚠ unrecognised UNITS {units!r} — acceleration assumed to be in g")
    return 1.0


# Magnitude scales that are NOT the moment magnitude (rejected outright).
_NON_MOMENT_MAG_SCALES = {
    "ml", "ms", "ms7", "mb", "mbh", "md", "me", "mjma", "k",
    "local", "surfacewave", "bodywave", "duration", "lg", "other",
}
# Scales that unambiguously mean moment magnitude.
_MOMENT_MAG_SCALES = {
    "mw", "mww", "mwc", "mwr", "mwb", "m", "moment", "momentmagnitude",
}


def is_moment_magnitude_field(key, value):
    """Return True only when a DYNA header field holds the moment magnitude.

    ESM DYNA headers may carry several magnitude scales, e.g.::

        MAGNITUDE_W: 6.50 MW
        MAGNITUDE_L: 6.30 ML

    Only Mw is used for seed selection, so ``MAGNITUDE_L`` (and any other
    non-moment scale) must be ignored.  A field qualifies when either:

    * its *key* names the moment scale — ``MW``, ``MAGNITUDE_W``,
      ``MAGNITUDE_MW``, ``MOMENT_MAGNITUDE`` — or
    * the *value* declares the scale — ``MAGNITUDE: 6.50 MW``.

    Fields whose key or declared scale names another scale (ML, MS, MB, MD,
    ...) are rejected.

    Parameters
    ----------
    key : str
        Lowercase or mixed-case header key (e.g. ``"MAGNITUDE_W"``).
    value : str
        Raw header value (e.g. ``"6.50 MW"``).

    Returns
    -------
    bool
        True only for the moment-magnitude field.
    """
    k = (key or "").lower()
    for ch in ("_", " ", "-", ".", ":"):
        k = k.replace(ch, "")

    tokens = (value or "").replace("=", " ").replace(",", " ").split()
    scale = ""
    if len(tokens) > 1:
        scale = "".join(tokens[1:]).lower()
        for ch in ("_", "-", "."):
            scale = scale.replace(ch, "")

    # An explicitly declared non-moment scale always wins (e.g. 6.5 ML)
    if scale in _NON_MOMENT_MAG_SCALES:
        return False
    if scale in _MOMENT_MAG_SCALES:
        return True

    # Key-based decision when the value declares no recognised scale
    if k.startswith("magnitude"):
        suffix = k[len("magnitude"):]
        # bare MAGNITUDE, or "MAGNITUDE (MW)"; or MAGNITUDE_W / MAGNITUDE_MW
        return suffix in ("", "(mw)", "w", "mw")
    if k in ("momentmagnitude", "moment"):
        return True
    return k in ("mw", "mww", "mwc", "mwr", "mwb")


def frequency_weights(frequencies):
    """
    Build a weight array for the given frequency vector.

    Frequencies inside [FREQ_BAND_LOW, FREQ_BAND_HIGH] get FREQ_WEIGHT_HIGH,
    outside get FREQ_WEIGHT_LOW.  Used to emphasise the 1-10 Hz engineering
    band when computing the squared distance (MSPE).
    """
    w = np.full_like(frequencies, FREQ_WEIGHT_LOW, dtype=float)
    w[(frequencies >= FREQ_BAND_LOW) & (frequencies <= FREQ_BAND_HIGH)] = FREQ_WEIGHT_HIGH
    return w


def interpolate_to_target(freq_from, spec_from, freq_to):
    """
    Interpolate a spectrum to the target GMPE frequency grid.

    Ensures that the RotD50 spectrum is defined at exactly the same
    frequencies as the target GMPE before score computation.  Uses
    log‑log interpolation when all values are positive (typical for
    response spectra), falling back to linear interpolation otherwise.

    Parameters
    ----------
    freq_from : ndarray  — source frequencies (Hz)
    spec_from : ndarray  — source spectral values (g)
    freq_to   : ndarray  — target frequencies (Hz)

    Returns
    -------
    spec_to   : ndarray  — interpolated spectral values at freq_to
    """
    # If already on the same grid, return a copy (no-op but safe)
    if len(freq_from) == len(freq_to) and np.allclose(freq_from, freq_to):
        return spec_from.copy()
    # Log‑log interpolation preserves spectral shape better
    if np.all(spec_from > 0) and np.all(freq_from > 0) and np.all(freq_to > 0):
        return np.exp(np.interp(np.log(freq_to), np.log(freq_from), np.log(spec_from)))
    # Linear fallback
    return np.interp(freq_to, freq_from, spec_from)


def compute_amplitude_matched_mspe(rotd50_sa, target_amp_g, frequencies, valid_mask):
    """
    Compute a second, amplitude-matched MSPE score.

    A normalising factor α is computed so that the average amplitude of
    the seed RotD50 matches the average amplitude of the target over the
    valid frequency range:

        α = mean(Target) / mean(RotD50)

    The scaled spectrum (α × RotD50) is then compared to the target using
    the same weighted MSPE formula.  This measures *shape* agreement
    independently of absolute amplitude.

    Parameters
    ----------
    rotd50_sa, target_amp_g : ndarray  — full-length arrays
    frequencies             : ndarray  — corresponding frequencies (Hz)
    valid_mask              : ndarray bool — mask of frequencies to include

    Returns
    -------
    mspe_amp : float  — amplitude-matched MSPE in percent
    scale    : float  — the normalising factor α
    scaled_sa : ndarray  — α × rotd50_sa (full length)
    """
    t_mean = float(np.mean(target_amp_g[valid_mask]))
    s_mean = float(np.mean(rotd50_sa[valid_mask]))
    scale = t_mean / s_mean if s_mean > 0 else 1.0
    scaled_sa = rotd50_sa * scale
    rel_err = ((scaled_sa[valid_mask] - target_amp_g[valid_mask])
               / target_amp_g[valid_mask]) ** 2
    w = frequency_weights(frequencies[valid_mask])
    mspe_amp = float(np.average(rel_err, weights=w) * 100.0)
    return mspe_amp, scale, scaled_sa


def read_peer_acc(filepath):
    """
    Read a PEER NGA .acc file and return (time, acc_array, metadata_dict).

    PEER format:
        Line 1: event_name, station, component
        Line 2: npts  dt  npad
        Line 3: (blank)
        Line 4+: acceleration values (space-separated, scientific notation)
    """
    with open(filepath) as f:
        lines = f.readlines()
    if len(lines) < 3:
        raise ValueError(f"File too short: {filepath}")

    line1 = lines[0].strip()
    parts = [p.strip() for p in line1.split(",")]
    event_name = parts[0] if len(parts) > 0 else ""
    station = parts[1] if len(parts) > 1 else ""
    component = parts[2] if len(parts) > 2 else ""

    meta_parts = lines[1].strip().split()
    npts = int(meta_parts[0])
    dt = float(meta_parts[1])
    npad = int(meta_parts[2]) if len(meta_parts) >= 3 else 0

    acc = []
    for line in lines[3:]:
        for token in line.strip().split():
            try:
                acc.append(float(token))
            except ValueError:
                pass

    acc_arr = np.array(acc[:npts], dtype=float)
    if npad > 0 and npad < len(acc_arr):
        acc_arr = acc_arr[npad:]

    metadata = {"event_name": event_name, "station": station,
                "component": component, "npts": len(acc_arr),
                "dt": dt, "npad": npad}
    return np.arange(len(acc_arr)) * dt, acc_arr, metadata

# ---------------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------------

def safe_float(value, default=0):
    """Parse *value* as float, returning *default* for empty/invalid input.

    ESM flatfile fields arrive as strings and are frequently blank, so every
    numeric read from a record goes through this helper.
    """
    try:
        return float(value) if value else default
    except (ValueError, TypeError):
        return default


def record_mw(record):
    """Moment magnitude of a flatfile record, or ``None`` if unusable.

    The scenario magnitude window is enforced on this value, so a record with
    a blank, non-numeric or non-positive ``mw`` cannot be ranked in
    magnitude–distance space.  Such records are DISCARDED by the search and
    must never inherit the target magnitude (which would make them look like
    a perfect match).

    Parameters
    ----------
    record : dict
        One flatfile record (``mw`` may be blank, ``""``, ``None`` or NaN).

    Returns
    -------
    float or None
        The moment magnitude, or ``None`` when the record has no usable Mw.
    """
    mw = safe_float(record.get("mw"), default=None)
    if mw is None or not math.isfinite(mw) or mw <= 0:
        return None
    return mw


def pair_proximity(comps, mag, hyp):
    """Composite M–R proximity of a station pair to the target scenario.

    Lower = closer to the target::

        |M_pair − M_target| + |R_hyp_pair − R_hyp_target| / 50

    A 50 km distance mismatch therefore weighs as much as one magnitude unit.
    """
    p_ns = comps.get("HNN") or next(iter(comps.values()))
    p_mag = p_ns.get("magnitude")
    p_dist = p_ns.get("distance") or hyp
    if p_mag is None or p_mag <= 0:
        # No usable Mw: the pair is not comparable in magnitude space, so it
        # must never outrank a pair with a real magnitude.
        return float("inf")
    return abs(p_mag - mag) + abs(p_dist - hyp) / 50.0


def map_rake_to_faulting(rake):
    """Map rake angle (°) to an ESM style-of-faulting code.

    .. note::
        The style of faulting is NOT a search criterion by default.  This
        mapping is only used when the user explicitly requests
        ``--style-of-faulting auto``; otherwise no ``style-of-faulting``
        parameter is sent to the ESM flatfile service and records of any
        focal mechanism are accepted.
    """
    if rake is None or rake == "None":
        return "SS,NF,TF"
    r = float(rake)
    if -30 <= r <= 30:
        return "SS"
    elif 30 <= r <= 150:
        return "TF"
    elif -150 <= r <= -30:
        return "NF"
    return "SS,NF,TF"


# Style-of-faulting codes accepted by the ESM flatfile service.
VALID_FAULTING_CODES = ("SS", "NF", "TF")


def resolve_faulting_filter(option, rake):
    """Resolve the optional ``--style-of-faulting`` value to an ESM code.

    The criterion is OPT-IN: with no option (the default) nothing is
    returned, so no ``style-of-faulting`` parameter is sent to ESM and
    records of any focal mechanism are accepted.

    Parameters
    ----------
    option : str or None
        Raw command-line value.  ``None``, ``""`` and ``"none"`` all mean
        "do not filter"; ``"auto"`` derives the code from the scenario rake
        angle; ``"SS"``, ``"NF"``, ``"TF"`` or a comma combination thereof
        (e.g. ``"SS,NF"``) are used verbatim.
    rake : float or str or None
        Scenario rake angle (°), used only when *option* is ``"auto"``.

    Returns
    -------
    str or None
        ESM style-of-faulting code(s), or ``None`` when the criterion is
        not applied.
    """
    if option is None:
        return None
    raw = str(option).strip()
    if raw == "" or raw.lower() in ("none", "no", "off"):
        return None
    if raw.lower() == "auto":
        return map_rake_to_faulting(rake)

    codes = [c.strip().upper() for c in raw.replace(";", ",").replace(" ", "").split(",") if c.strip()]
    invalid = [c for c in codes if c not in VALID_FAULTING_CODES]
    if not codes or invalid:
        raise SystemExit(
            f"  ❌ Invalid --style-of-faulting value {option!r}.\n"
            f"     Use 'auto', 'none', or a comma combination of "
            f"{', '.join(VALID_FAULTING_CODES)} (e.g. SS,NF).")
    # Preserve the canonical order SS,NF,TF and drop duplicates
    ordered = [c for c in VALID_FAULTING_CODES if c in codes]
    return ",".join(ordered)


def read_target_spectrum(filepath):
    """
    Read an RSPMatch target spectrum .tgt file.

    Format:
        Line 0: filename header (ignored)
        Line 1: npts 1
        Line 2: 0.050000  (damping, ignored)
        Line 3+: freq 0 1000  SA   (SA = spectral accel  in g)

    Returns
        freq : ndarray of frequencies (Hz)
        amp  : ndarray of SA (g)
    """
    freq, amp = [], []
    with open(filepath) as f:
        for _ in range(3):
            next(f)
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 4:
                freq.append(float(parts[0]))
                amp.append(float(parts[3]))
    if not freq:
        raise ValueError(f"No data read from target file: {filepath}")
    return np.array(freq), np.array(amp)


def write_peer_acc(filepath, event_name, station, component, acc, dt, npad=0):
    """
    Write acceleration data in PEER NGA .acc format.

    Line 1: event_name, station, component
    Line 2: npts  dt  npad
    Line 3: (blank)
    Line 4+: acc values (6 per line, .6e format)
    """
    npts = len(acc)
    with open(filepath, "w") as f:
        f.write(f"{event_name}, {station}, {component}\n")
        f.write(f"{npts:10d} {dt:15.7e} {npad}\n")
        # No blank line — data starts immediately on the next line
        for i in range(0, npts, 6):
            chunk = acc[i:i+6]
            f.write(" ".join(f"{v:15.7e}" for v in chunk) + "\n")


def write_tgt_spectrum(filepath, station, frequencies, sa_g, damping=5):
    """
    Write a RotD50 response spectrum in RSPMatch .tgt format.

    This produces files compatible with read_target_spectrum() so they
    can be used directly as target spectra in subsequent RSPMatch runs.

    Format (RSPMatch .tgt):
        Line 1: rot50_STATION  (filename header, free text)
        Line 2: nfreqs 1
        Line 3: damping_ratio  (e.g. 0.050000)
        Line 4+: freq  0  1000  SA_in_g

    Parameters
    ----------
    filepath : str
        Full path to the output .tgt file.
    station : str
        Station code (used in the header line).
    frequencies : ndarray
        Frequency array (Hz).
    sa_g : ndarray
        Spectral acceleration in g (same length as frequencies).
    damping : int
        Damping ratio in percent (default 5).
    """
    damp_frac = damping / 100.0
    nf = len(frequencies)
    with open(filepath, "w") as f:
        f.write(f"rot50_{station}\n")
        f.write(f"{nf:10d} {1:10d}\n")
        f.write(f"{damp_frac:10.6f}\n")
        for i in range(nf):
            f.write(f"{frequencies[i]:15.6e} {0:15.6e} {1000:10d} {sa_g[i]:15.7e}\n")


def compute_response_spectrum(acc, dt, frequencies, damping=5):
    """
    Compute acceleration response spectrum using the Newmark-beta
    method (replicates signal_analysis.mytools.response() without
    requiring ObsPy).

    Parameters
    ----------
    acc : ndarray
        Acceleration time series (cm/s²).
    dt : float
        Sampling interval (s).
    frequencies : ndarray
        Frequencies at which to compute SA.
    damping : int
        Damping ratio in percent (default 5).

    Returns
    -------
    sa : ndarray  — spectral acceleration (cm/s²)
    """
    damp = damping / 100.0
    periods = 1.0 / frequencies
    npts = len(acc)
    nf = len(periods)
    sa = np.zeros(nf)
    sqd = np.sqrt(1.0 - damp ** 2)

    for j in range(nf):
        T = periods[j]
        dp = T / 10.0
        elle = int(dt / dp + 1.0 - 0.00001) if dp < dt else 1
        dtl = dt / elle
        omega = 2.0 * np.pi / T
        w2 = omega ** 2
        w2d = w2 * dtl
        wsqd = omega * sqd
        zeta = np.exp(-damp * omega * dtl)
        xt = wsqd * dtl
        sxt = np.sin(xt)
        dsxt = damp * sxt / sqd
        cxt = np.cos(xt)
        a11 = zeta * (dsxt + cxt)
        a12 = zeta * sxt / wsqd
        a21 = -a12 * w2
        a22 = zeta * (cxt - dsxt)

        ga1 = acc[0]
        v0 = 0.0
        a0 = -ga1
        amax = 0.0

        for i in range(npts - 1):
            dx = (acc[i + 1] - acc[i]) / elle
            dxwd = dx / w2d
            if elle == 1:
                ga1 = acc[i + 1]
                vdxwd = v0 + dxwd
                v1 = a11 * vdxwd + a12 * a0 - dxwd
                a1 = a21 * vdxwd + a22 * a0
                xa1 = ga1 + a1
                sa1 = abs(xa1)
                if sa1 > amax:
                    amax = sa1
                v0 = v1
                a0 = a1
            else:
                for _ in range(elle):
                    ga1 = ga1 + dx
                    vdxwd = v0 + dxwd
                    v1 = a11 * vdxwd + a12 * a0 - dxwd
                    a1 = a21 * vdxwd + a22 * a0
                    xa1 = ga1 + a1
                    sa1 = abs(xa1)
                    if sa1 > amax:
                        amax = sa1
                    v0 = v1
                    a0 = a1

        sa[j] = amax

    return sa


# ---------------------------------------------------------------------------
# ESM API queries
# ---------------------------------------------------------------------------

def query_esm_flatfile(params, timeout=120):
    """
    Query the ESM flatfile CSV web service.
    Returns a list of dicts (one per record), or None on failure.

    The response is semicolon-delimited CSV; the first row provides
    column names (see ESM flatfile docs for field definitions).
    """
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE

    qs = "&".join(
        f"{k}={urllib_quote(str(v))}"
        for k, v in params.items() if v is not None
    )
    url = f"{ESM_FLATFILE_URL}?{qs}"
    try:
        req = urllib.request.Request(url)
        with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
            content = resp.read().decode("utf-8", errors="replace")
        reader = csv.DictReader(io.StringIO(content), delimiter=";")
        return list(reader)
    except Exception as e:
        print(f"  ❌ ESM flatfile query failed: {e}")
        return None


def urllib_quote(s):
    """Minimal URL encoding for query parameters."""
    s = str(s)
    return s.replace(" ", "%20").replace(",", "%2C").replace(":", "%3A")


# Process-wide HTTP session (connection reuse across ESM requests).
_HTTP_SESSION = None


def _get_http_session():
    """Return a reused requests.Session, or None when requests is unavailable.

    Reusing one Session keeps the TCP/TLS connection alive across the
    per-station ESM calls instead of opening a new connection for every
    request.  Certificate handling mirrors the urllib fallback (CERT_NONE).
    """
    global _HTTP_SESSION
    if requests is None:
        return None
    if _HTTP_SESSION is None:
        from requests.adapters import HTTPAdapter
        session = requests.Session()
        session.verify = False
        adapter = HTTPAdapter(pool_connections=8, pool_maxsize=8, max_retries=0)
        session.mount("https://", adapter)
        session.mount("http://", adapter)
        try:
            import urllib3
            urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        except Exception:
            pass
        _HTTP_SESSION = session
    return _HTTP_SESSION


def _http_get_bytes_requests(url, timeout):
    """GET *url* through the reused Session, retrying transient failures."""
    session = _get_http_session()
    last_exc = None
    for attempt in range(1, DOWNLOAD_MAX_ATTEMPTS + 1):
        try:
            resp = session.get(url, timeout=timeout)
            if resp.status_code in DOWNLOAD_RETRY_STATUS:
                raise requests.exceptions.HTTPError(
                    f"HTTP {resp.status_code}", response=resp)
            resp.raise_for_status()
            return resp.content, resp.headers.get("Content-Type", "")
        except requests.exceptions.HTTPError as e:
            status = getattr(getattr(e, "response", None), "status_code", None)
            if status not in DOWNLOAD_RETRY_STATUS:
                raise  # 4xx etc. — not transient, do not retry
            last_exc = e
        except (requests.exceptions.ConnectionError,
                requests.exceptions.Timeout) as e:
            last_exc = e
        if attempt < DOWNLOAD_MAX_ATTEMPTS:
            delay = DOWNLOAD_BACKOFF_BASE * (2 ** (attempt - 1))
            print(f"      ↻ ESM request failed ({last_exc}); "
                  f"retry {attempt}/{DOWNLOAD_MAX_ATTEMPTS - 1} in {delay:.0f}s")
            time.sleep(delay)
    raise last_exc


def _http_get_bytes_urllib(url, timeout, ctx):
    """urllib fallback with the same retry/backoff policy."""
    last_exc = None
    for attempt in range(1, DOWNLOAD_MAX_ATTEMPTS + 1):
        try:
            req = urllib.request.Request(url)
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                return resp.read(), resp.headers.get("Content-Type", "")
        except urllib.error.HTTPError as e:
            if e.code not in DOWNLOAD_RETRY_STATUS:
                raise  # not transient
            last_exc = e
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last_exc = e
        if attempt < DOWNLOAD_MAX_ATTEMPTS:
            delay = DOWNLOAD_BACKOFF_BASE * (2 ** (attempt - 1))
            print(f"      ↻ ESM request failed ({last_exc}); "
                  f"retry {attempt}/{DOWNLOAD_MAX_ATTEMPTS - 1} in {delay:.0f}s")
            time.sleep(delay)
    raise last_exc


def download_esm_waveform(event_id, stations=None, catalog="ESM", timeout=180,
                          token_file=None):
    """
    Download processed waveforms from ESM event-data service as ASCII (DYNA) ZIP.

    Parameters
    ----------
    event_id : str
        ESM event ID (e.g. 'EMSC-20161030_0000029').
    stations : list of str or None
        Station codes to filter; if None, all stations are downloaded.
    catalog : str
        Source catalog (default ESM).
    timeout : int
        Request timeout in seconds.

    Returns
    -------
    bytes of the ZIP file, or None on failure.
    """
    params = {
        "eventid": event_id,
        "catalog": catalog,
        "format": "ascii",
        "processing-type": "MP",
        "data-type": "ACC",
    }
    if stations:
        params["station"] = ",".join(stations)

    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE

    qs = "&".join(
        f"{k}={urllib_quote(str(v))}" for k, v in params.items()
    )
    url = f"{ESM_EVENTDATA_URL}?{qs}"
    try:
        # Reuse one HTTP connection; retry only transient failures.
        if _get_http_session() is not None:
            data, ct = _http_get_bytes_requests(url, timeout)
        else:
            data, ct = _http_get_bytes_urllib(url, timeout, ctx)
        print(f"      Downloaded {len(data)} bytes (Content-Type: {ct})")
        # Detect non-ZIP responses (e.g. HTML error pages)
        if len(data) < 4 or data[:2] != b"PK":
            preview = data[:200].decode("utf-8", errors="replace")
            print(f"      ⚠ Not a ZIP file. First bytes: {preview[:120]}...")
            return None
        return data
    except Exception as e:
        print(f"  ⚠ Download failed for event {event_id}: {e}")
        return None


# ---------------------------------------------------------------------------
# DYNA → PEER conversion
# ---------------------------------------------------------------------------

def parse_dyna_ascii(content_bytes):
    """
    Parse an ESM DYNA 1.2 ASCII file and extract acceleration data.

    DYNA format from ESM (ASCII export):
      - Multi-line header with metadata lines starting with '#' or '!'
      - Data section with 3 columns: NS, EW, UD  (acceleration in cm/s²)

    Parameters
    ----------
    content_bytes : bytes
        Raw content of one ASCII file from the ESM ZIP.

    Returns
    -------
    dict with keys:
        event_name, station, network, channel, dt, npts,
        ns_data (ndarray), ew_data (ndarray), ud_data (ndarray)
    or None if parsing fails.
    """
    text = content_bytes.decode("utf-8", errors="replace")
    lines = text.split("\n")

    metadata = {
        "event_id": "",
        "event_name": "",
        "station": "",
        "network": "",
        "units": "",
        "dt": None,
        "magnitude": None,     # Mw from file header
        "hyp_dist": None,      # hypocentral distance (km)
        "epi_dist": None,      # epicentral distance (km)
        "vs30": None,          # Vs30 (m/s)
        "depth": None,         # event depth (km)
        "rake": None,          # rake angle (°)
    }

    ns, ew, ud = [], [], []
    data_section = False
    dt_from_data = None

    for i, raw_line in enumerate(lines):
        line = raw_line.strip()
        if not line:
            continue

        # --- Header parsing (before data) ---
        if not data_section:
            lower = line.lower()

            # Lines containing ":" before data starts are header metadata
            if ": " in line or line.startswith("#") or line.startswith("!"):
                # Extract key:value metadata
                if ": " in line:
                    key, _, val = line.partition(": ")
                    val = val.strip()
                    kl = key.lower()
                    if "event_id" in kl or "event id" in kl:
                        # ESM DYNA header: EVENT_ID: IT-2012-0010
                        metadata["event_id"] = val.strip()
                    elif "event_name" in kl or "event name" in kl:
                        # ESM writes "EVENT_NAME: None" when unnamed
                        if val.strip().lower() not in ("", "none", "nan", "unknown"):
                            metadata["event_name"] = val.strip()
                    elif "station" in kl and "code" in kl:
                        # Get last word as station code
                        words = val.replace(",", "").split()
                        if words:
                            metadata["station"] = words[-1]
                    elif "station" in kl and not metadata["station"]:
                        words = val.replace(",", "").split()
                        if words:
                            metadata["station"] = words[-1]
                    elif "unit" in kl:
                        metadata["units"] = val.strip()
                    elif "magnitude" in kl or "mw" in kl:
                        # ONLY the moment magnitude (MAGNITUDE_W / MW) is used.
                        # Other scales (MAGNITUDE_L = ML, MS, MB, MD, ...) are
                        # ignored even when they appear first in the header.
                        # Zero values are rejected.
                        if (metadata["magnitude"] is None
                                and is_moment_magnitude_field(key, val)):
                            try:
                                v = float(val.split()[0])
                                if v != 0:
                                    metadata["magnitude"] = v
                            except (ValueError, IndexError):
                                pass
                    elif "epicentral" in kl or "epi_dist" in kl:
                        try:
                            metadata["epi_dist"] = float(val.split()[0])
                        except (ValueError, IndexError):
                            pass
                    elif "vs30" in kl or "vs30" in kl.replace(" ", ""):
                        try:
                            metadata["vs30"] = float(val.split()[0])
                        except (ValueError, IndexError):
                            pass
                    elif "depth" in kl and "event" in kl:
                        try:
                            metadata["depth"] = float(val.split()[0])
                        except (ValueError, IndexError):
                            pass
                    elif "rake" in kl:
                        try:
                            metadata["rake"] = float(val.split()[0])
                        except (ValueError, IndexError):
                            pass
                    elif "dt" in kl or "delta" in kl or "sampling" in kl or "rate" in kl:
                        for word in val.replace("=", " ").split():
                            try:
                                fv = float(word)
                                if 0.0001 < fv < 10.0:
                                    dt_from_data = fv
                                    break
                            except ValueError:
                                continue
                continue  # still a header line

            # Look for explicit dt / sampling rate in non-":" header lines
            if "dt" in lower or "delta" in lower or "sampling" in lower or "rate" in lower:
                for word in line.replace("=", " ").replace(":", " ").split():
                    try:
                        val = float(word)
                        if 0.0001 < val < 10.0:
                            dt_from_data = val
                            break
                    except ValueError:
                        continue

            # Detect data start: first line with numeric values
            try:
                parts = line.split()
                floats = [float(p) for p in parts]
                ncol = len(floats)
                if ncol >= 3:
                    # Multi-column DYNA format: NS, EW, UD
                    data_section = True
                    ns.append(floats[0])
                    ew.append(floats[1])
                    ud.append(floats[2])
                    continue
                elif ncol == 1:
                    # Single-column format (each component in its own file)
                    data_section = True
                    ns.append(floats[0])  # store in NS initially
                    continue
                elif ncol == 2:
                    data_section = True
                    ns.append(floats[0])
                    ew.append(floats[1])
                    ud.append(0.0)
                    continue
            except ValueError:
                continue

        # --- Data section ---
        if data_section:
            try:
                vals = [float(x) for x in line.split()]
                nv = len(vals)
                if nv >= 3:
                    ns.append(vals[0])
                    ew.append(vals[1])
                    ud.append(vals[2])
                elif nv == 2:
                    ns.append(vals[0])
                    ew.append(vals[1])
                    ud.append(0.0)
                elif nv == 1:
                    # Single-column: append to NS; EW/UD get dummy
                    ns.append(vals[0])
                    ew.append(0.0)
                    ud.append(0.0)
            except ValueError:
                continue

    if len(ns) == 0:
        return None

    dt = metadata["dt"] if metadata["dt"] is not None else (dt_from_data or 0.005)

    return {
        "event_id": metadata["event_id"],
        "event_name": metadata["event_name"] or "Unknown",
        "station": metadata["station"] or "UNK",
        "network": metadata["network"] or "",
        "units": metadata["units"],
        "dt": float(dt),
        "npts": len(ns),
        "ns_data": np.array(ns, dtype=float),
        "ew_data": np.array(ew, dtype=float),
        "ud_data": np.array(ud, dtype=float),
        "magnitude": metadata["magnitude"],
        "hyp_dist": math.sqrt(metadata["epi_dist"]**2 + metadata["depth"]**2)
                     if metadata["epi_dist"] is not None and metadata["depth"] is not None
                     else metadata.get("hyp_dist"),
        "epi_dist": metadata["epi_dist"],
        "vs30": metadata["vs30"],
        "depth": metadata["depth"],
        "rake": metadata["rake"],
    }


def convert_esm_zip_to_peer(zip_bytes, output_dir, station_prefix="", event_name=""):
    """
    Extract ESM DYNA ZIP → write individual PEER .acc files.

    Each DYNA file yields two .acc files (HNN = NS, HNE = EW).
    Returns list of dicts with keys:
        peer_filename, event_name, station, channel, acc (ndarray), dt, pga
    """
    results = []
    try:
        with zipfile.ZipFile(io.BytesIO(zip_bytes)) as z:
            names = z.namelist()
            if not names:
                print("      ⚠ ZIP is empty")
                return results

            names_str = ", ".join(names[:6])
            ellipsis = " ..." if len(names) > 6 else ""
            print(f"      ZIP contains {len(names)} file(s): {names_str}{ellipsis}")
            for idx, fname in enumerate(names):
                # Skip non-data files (READMEs, metadata, etc.)
                ext = os.path.splitext(fname)[1].lower()
                if ext not in (".txt", ".asc", ".dat", ".acc"):
                    continue

                base = os.path.splitext(fname)[0]

                try:
                    raw = z.read(fname)
                except Exception:
                    print(f"      ⚠ Could not read {fname} from ZIP")
                    continue

                if len(raw) < 20:
                    print(f"      ⚠ {fname} too small ({len(raw)} bytes), skipping")
                    continue

                parsed = parse_dyna_ascii(raw)
                if parsed is None:
                    preview = raw[:200].decode("utf-8", errors="replace")
                    print(f"      ⚠ Could not parse {fname}. Preview: {preview[:100]}...")
                    continue

                ev = event_name or parsed["event_name"]
                stn = station_prefix or parsed["station"]
                dt = parsed["dt"]

                # Read the unit declared in the DYNA header and convert to g
                # (PEER .acc expects g).  ESM writes UNITS: cm/s^2.
                factor = units_to_g_factor(parsed.get("units", ""))
                if factor != 1.0:
                    parsed["ns_data"] = parsed["ns_data"] / factor
                    parsed["ew_data"] = parsed["ew_data"] / factor
                    parsed["ud_data"] = parsed["ud_data"] / factor

                # If station still unknown, extract from filename
                # Format: NETWORK.STATION.LOCATION.CHANNEL...
                if stn in ("UNK", "") and "." in base:
                    parts = base.split(".")
                    if len(parts) >= 2:
                        stn = parts[1]

                # Detect channel from filename (e.g. ...HNE... or ...HNN...)
                fname_upper = fname.upper()
                ns_data = parsed["ns_data"]
                ew_data = parsed["ew_data"]

                # Check if this is a multi-component file (3 columns with data)
                has_multi_comp = np.any(np.abs(ew_data) > 1e-10) or len(np.unique(ew_data)) > 1

                # Common metadata extracted from the DYNA file header
                meta_extras = {
                    "magnitude": parsed.get("magnitude"),
                    "distance": parsed.get("hyp_dist") or parsed.get("epi_dist"),
                    "vs30_val": parsed.get("vs30"),
                    "depth": parsed.get("depth"),
                }
                if has_multi_comp:
                    # Multi-column DYNA: create both HNN and HNE
                    peer_ns = f"{base}_HNN.acc"
                    write_peer_acc(os.path.join(output_dir, peer_ns),
                                   ev, stn, "HNN", ns_data, dt)
                    results.append({"peer_filename": peer_ns, "event_name": ev,
                                    "station": stn, "channel": "HNN",
                                    "acc": ns_data, "dt": dt,
                                    "pga": float(np.max(np.abs(ns_data))),
                                    **meta_extras})

                    peer_ew = f"{base}_HNE.acc"
                    write_peer_acc(os.path.join(output_dir, peer_ew),
                                   ev, stn, "HNE", ew_data, dt)
                    results.append({"peer_filename": peer_ew, "event_name": ev,
                                    "station": stn, "channel": "HNE",
                                    "acc": ew_data, "dt": dt,
                                    "pga": float(np.max(np.abs(ew_data))),
                                    **meta_extras})
                else:
                    # Single-column file: detect channel from filename
                    if "HNE" in fname_upper or "EW" in fname_upper:
                        channel = "HNE"
                        acc_data = ns_data
                    elif "HNN" in fname_upper or "NS" in fname_upper:
                        channel = "HNN"
                        acc_data = ns_data
                    elif "HNZ" in fname_upper or "UD" in fname_upper or "Z" in fname_upper:
                        # Skip vertical component
                        continue
                    else:
                        # Default: treat as HNN
                        channel = "HNN"
                        acc_data = ns_data

                    peer_name = f"{base}_{channel}.acc"
                    write_peer_acc(os.path.join(output_dir, peer_name),
                                   ev, stn, channel, acc_data, dt)
                    results.append({"peer_filename": peer_name, "event_name": ev,
                                    "station": stn, "channel": channel,
                                    "acc": acc_data, "dt": dt,
                                    "pga": float(np.max(np.abs(acc_data))),
                                    **meta_extras})
    except zipfile.BadZipFile:
        print("  ⚠ Bad ZIP file received (not a valid ZIP archive)")
    return results


# ---------------------------------------------------------------------------
# Seed ranking
# ---------------------------------------------------------------------------

def compute_rotd50(acc_ns, acc_ew, dt, frequencies, damping=5,
                   full_output=True):
    """
    Compute RotD50 response spectrum using pyrotd (C-accelerated).

    Rotates the two horizontal components at 1° increments (0–179°),
    computes response spectra at each angle, and takes the 50th
    percentile (RotD50) as defined in Boore (2010).

    Parameters
    ----------
    acc_ns, acc_ew : ndarray
        Acceleration time series for NS and EW components (g).
    dt : float
        Sampling interval (s).
    frequencies : ndarray
        Frequencies at which to compute RotD50.
    damping : int
        Damping ratio in percent (default 5).
    full_output : bool
        If True (default), also return individual component SAs (sa_ns, sa_ew)
        for plotting.  If False, skip them (faster).

    Returns
    -------
    rotd50 : ndarray  — RotD50 spectral acceleration (g)
    sa_ns  : ndarray  — NS component SA (g), or None if full_output=False
    sa_ew  : ndarray  — EW component SA (g), or None if full_output=False
    """
    t = np.arange(len(acc_ns)) * dt
    rotd50, _, _ = _sa_tool.rotresp(t, acc_ns, t, acc_ew,
                                     freq=frequencies, damp=damping, per=[50])
    if full_output:
        # Individual component SAs — use the pure-Python Newmark-β method
        # (pyrotd-based approach was tried but caused inhomogeneous-shape
        #  errors for certain stations; keeping this reliable fallback).
        sa_ns = compute_response_spectrum(acc_ns, dt, frequencies, damping)
        sa_ew = compute_response_spectrum(acc_ew, dt, frequencies, damping)
    else:
        sa_ns = sa_ew = None
    return rotd50, sa_ns, sa_ew


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

CSV_FIELDS = [
    "pair_number", "file_ns", "file_ew",
    "event_name", "station",
    "magnitude", "distance_km", "vs30",
    "score", "rotd50_mape_pct",
    "score_amp", "mspe_amp_pct",
    "scale",
    "pga_ns_g", "pga_ew_g",
]


def write_metadata_csv(filepath, rows):
    """Write seeds metadata CSV."""
    with open(filepath, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  ✓ Metadata: {filepath}")


def print_summary(seeds_info, filepath=None):
    """Print a formatted summary table to screen and optionally to a file.

    If *filepath* is given, the same output is appended to that file.
    """
    if not seeds_info:
        return
    lines = []
    hdr = (f"{'Pair':>5}  {'Event':>22}  {'Station':>10}  {'Mag':>5}  "
           f"{'R_hyp':>6}  {'Vs30':>6}  "
           f"{'Score':>6}  {'MSPE%':>7}  "
           f"{'+Score':>6}  {'+MSPE%':>7}  "
           f"{'α':>7}  {'PGA_NS[g]':>9}  {'PGA_EW[g]':>9}")
    sep = "-" * len(hdr)
    lines.append(hdr)
    lines.append(sep)
    for s in seeds_info:
        lines.append(
            f"{s['pair_number']:>5}  {s['event_name'][:22]:>22}  {s['station'][:10]:>10}  "
            f"{s['magnitude']:>5.1f}  {s['distance_km']:>6.0f}  "
            f"{s['vs30']:>6.0f}  "
            f"{s['score']:>6.1f}  {s['rotd50_mape_pct']:>7.2f}  "
            f"{s['score_amp']:>6.1f}  {s['mspe_amp_pct']:>7.2f}  "
            f"{s['scale']:>7.4f}  "
            f"{s['pga_ns_g']:>9.4f}  {s['pga_ew_g']:>9.4f}")
    lines.append(sep)
    lines.append(f"Total: {len(seeds_info)} station pairs ({len(seeds_info)*2} waveform files)")
    lines.append("Score = 100 − MSPE_amp  |  α = mean(Target)/mean(RotD50)")
    lines.append("Ranked by Score (amplitude-weighted, shape only) — file001 = best shape match")

    # Always print to screen
    for line in lines:
        print(line)

    # Optionally save to file
    if filepath:
        with open(filepath, "w") as f:
            f.write("=" * len(hdr) + "\n")
            f.write("  Seed accelerograms — RotD50 comparison synthesis\n")
            f.write(f"  Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write("=" * len(hdr) + "\n\n")
            f.write("\n".join(lines) + "\n")
        print(f"  ✓ Synthesis: {filepath}")


# ---------------------------------------------------------------------------
# Broadening logic
# ---------------------------------------------------------------------------

def build_tiers(mag, depth, epi, vs30, faulting):
    """
    Build tiered search parameter sets from narrowest to broadest.

    Each tier progressively relaxes one or more of the waveform search criteria
    to increase the number of candidate records when the initial search yields
    too few.  Depth tolerance is asymmetric: -5 km (shallower), +10 km (deeper).

    SEARCH CRITERIA PER TIER (Vs30 relaxed first):
    ┌──────────────┬───────────┬──────────────┬────────────┬──────────────┐
    │ Tier         │ Mag range │ Depth offset │ Hyp tol¹  │ Vs30 range   │
    ├──────────────┼───────────┼──────────────┼────────────┼──────────────┤
    │ Initial      │ ±0.5      │ -5 / +10 km  │ ±10 km     │ ±200 m/s     │
    │ Tier 1 (Vs30)│ ±0.5      │ -5 / +10 km  │ ±10 km     │ ±500 m/s     │
    │ Tier 2 (NoVs)│ ±0.5      │ -5 / +10 km  │ ±10 km     │ unfiltered   │
    │ Tier 3 (Hyp) │ ±0.5      │ -5 / +10 km  │ ±20 km     │ unfiltered   │
    │ Tier 4 (Mag) │ ±1.0      │ -5 / +10 km  │ ±30 km     │ unfiltered   │
    └──────────────┴───────────┴──────────────┴────────────┴──────────────┘
    ¹ Hypocentral distance tolerance (applied client-side after API query).
      Vs30 is widened first (Tier 1), then dropped entirely (Tier 2),
      before expanding hypocentral distance (Tier 3) and magnitude (Tier 4).

    NOTE: the conditional magnitude ±2.0 tier is NOT included here — it is
    built by build_extreme_tier() and executed only when the number of
    retrieved waveforms is lower than LOW_COUNT_WAVEFORM_THRESHOLD (10).

    Parameters
    ----------
    mag, depth, epi, vs30, faulting : float/str
        Target scenario parameters from config.  ``faulting`` is accepted for
        signature compatibility but is NOT a tier criterion: the style of
        faulting is deliberately not imposed on the search.
    """
    return [
        {"label": "Initial search",
         "mag_range": 0.5, "depth": (-5, 10), "hyp_tol": 10, "vs30_range": 200},
        {"label": "Tier 1: Vs30 widened (±500 m/s)",
         "mag_range": 0.5, "depth": (-5, 10), "hyp_tol": 10, "vs30_range": 500},
        {"label": "Tier 2: Vs30 filter removed",
         "mag_range": 0.5, "depth": (-5, 10), "hyp_tol": 10, "vs30_range": None},
        {"label": "Tier 3: Hyp-distance expanded (±20 km)",
         "mag_range": 0.5, "depth": (-5, 10), "hyp_tol": 20, "vs30_range": None},
        {"label": "Tier 4: Magnitude expanded (±1.0), hyp max (±30 km)",
         "mag_range": 1.0, "depth": (-5, 10), "hyp_tol": 30, "vs30_range": None},
    ]


def build_extreme_tier():
    """
    Build the CONDITIONAL extreme tier (magnitude ±2.0).

    This tier is deliberately kept OUT of build_tiers() because it must be
    applied ONLY and IF ONLY the number of retrieved waveforms is lower than
    LOW_COUNT_WAVEFORM_THRESHOLD (10 waveforms = 5 station pairs).  When that
    condition is met, magnitude is widened to ±2.0 while every other criterion
    stays at its widest regular value (no Vs30 filter, ±30 km R_hyp tolerance).
    """
    return {
        "label": (f"Tier 5 (conditional): Magnitude expanded (±{EXTREME_MAG_RANGE}), "
                  f"hyp max (±30 km) — only if <{LOW_COUNT_WAVEFORM_THRESHOLD} waveforms"),
        "mag_range": EXTREME_MAG_RANGE,
        "depth": (-5, 10),
        "hyp_tol": 30,
        "vs30_range": None,
        "conditional": True,
        "trigger_below": LOW_COUNT_WAVEFORM_THRESHOLD,
    }


def params_from_tier(tier, mag, depth, epi, vs30, faulting):
    """Build flatfile query dict from a tier definition.

    CRITERIA APPLIED IN THIS FUNCTION (ESM API query parameters):
    ------------------------------------------------------------------
    1. MAGNITUDE RANGE        → min-magnitude / max-magnitude
    2. EPICENTRAL DISTANCE    → min-epicentral-distance / max-epicentral-distance
                               (loose pre-filter; the strict hypocentral-distance
                                filter is applied client-side after the query)
    3. EVENT DEPTH RANGE      → min-event-depth / max-event-depth
                               (asymmetric: shallower limit = -5 km, deeper = +10 km)
    4. Vs30 RANGE             → min-vs30 / max-vs30  (may be omitted in wide tiers)
    5. QUALITY CLASS          → quality-class = "BEST,GOOD"
    6. PROCESSING TYPE        → processing-type = "MP" (manually processed)
    7. OUTPUT FORMAT          → output-format = "csv"

    STYLE OF FAULTING IS OPT-IN: `style-of-faulting` is sent ONLY when
    ``faulting`` is a non-empty code string (i.e. the user passed
    ``--style-of-faulting``).  By default ``faulting`` is ``None`` and no
    focal-mechanism filter is applied.

    The hypocentral-distance filter is applied in Python after the
    query (epicentral distance is used as a loose pre-filter in the
    API call, then hyp_dist is checked client-side).
    """
    # Loose epicentral pre-filter: enough to cover the hyp tolerance
    epi_extra = tier["hyp_tol"] + (depth or 0)
    p = {
        # round() avoids float artefacts such as 3.4000000000000004 in the URL
        "min-magnitude": str(round(max(mag - tier["mag_range"], 0), 2)),
        "max-magnitude": str(round(mag + tier["mag_range"], 2)),
        "min-epicentral-distance": str(max(epi - epi_extra, 0)),
        "max-epicentral-distance": str(epi + epi_extra),
        "quality-class": "BEST,GOOD",
        "processing-type": "MP",
        "output-format": "csv",
        "include-fields": (
            "esm_event_id,event_source_name,mw,ev_depth_km,"
            "epi_dist,hyp_dist,fm_type_code,network_code,"
            "station_code,channel_code,preferred_vs30_m_s,"
            "vs30_m_s,rotd50_pga,quality_class,processing_type"
        ),
    }
    # OPT-IN criterion: the focal mechanism is filtered only when explicitly
    # requested (--style-of-faulting); by default `faulting` is None.
    if faulting:
        p["style-of-faulting"] = faulting
    if tier.get("vs30_range") is not None:
        p["min-vs30"] = str(max(vs30 - tier["vs30_range"], 0))
        p["max-vs30"] = str(vs30 + tier["vs30_range"])
    depth_offsets = tier.get("depth")
    if depth_offsets is not None:
        d_min, d_plus = depth_offsets
        p["min-event-depth"] = str(max(depth + d_min, 0))
        p["max-event-depth"] = str(depth + d_plus)
    return p


def format_params_short(p):
    """Short human-readable representation of query parameters."""
    parts = []
    for k in ("min-magnitude", "max-magnitude", "min-epicentral-distance",
              "max-epicentral-distance", "min-event-depth",
              "max-event-depth", "min-vs30", "max-vs30"):
        v = p.get(k)
        if v is not None:
            # Use shorter labels
            label = k.replace("min-", "").replace("max-", "").replace("-", " ")
            parts.append(f"{label}={v}")
    if p.get("style-of-faulting"):
        parts.append(f"style of faulting={p['style-of-faulting']}")
    return "  " + ", ".join(parts) if parts else "  (no distance/depth filters)"


def cap_per_event(items, event_key, cap, total_limit=None, item_key=None):
    """Select items in order, limiting how many may come from the same event.

    Implements the per-event diversity criterion: at most *cap* records may
    be taken from one event, so a single well-recorded earthquake cannot fill
    the whole selection.  Items are assumed to be pre-sorted best-first, so
    the kept ones are the highest-ranked per event.

    Parameters
    ----------
    items : sequence
        Pre-sorted candidates (best first).
    event_key : callable
        Returns the event identifier for a single item.
    cap : int or None
        Maximum number of items (or of distinct ``item_key`` values, see
        below) per event.  ``None`` means the criterion is relaxed
        (no per-event limit).
    total_limit : int or None
        Optional overall cap on the returned list length.
    item_key : callable or None
        When given, the cap counts *distinct item_key values* per event
        instead of raw items.  Used with ``item_key=station`` on channel-level
        flatfile records so that the limit applies to station records
        (3 stations = 6 HNN/HNE files) and an event never yields a station
        with only one of its two horizontal components kept.

    Returns
    -------
    list
        The selected items, preserving the original order.
    """
    if cap is None:
        out = list(items)
        return out[:total_limit] if total_limit is not None else out

    out = []
    counts = {}
    groups = {}
    for item in items:
        ev = event_key(item)
        if item_key is not None:
            grp = groups.setdefault(ev, set())
            ik = item_key(item)
            if ik not in grp and len(grp) >= cap:
                continue
            grp.add(ik)
        else:
            if counts.get(ev, 0) >= cap:
                continue
            counts[ev] = counts.get(ev, 0) + 1
        out.append(item)
        if total_limit is not None and len(out) >= total_limit:
            break
    return out


# ---------------------------------------------------------------------------
# Run configuration & shared state
# ---------------------------------------------------------------------------

@dataclass
class RunContext:
    """Run inputs plus the results accumulated by each pipeline stage.

    The stages never talk to each other directly: each one reads what it
    needs from this object and stores its own output back onto it.  This
    keeps :func:`main` free of I/O and of intermediate bookkeeping
    variables, and makes every stage individually testable.
    """

    # ---- CLI / paths ----------------------------------------------------
    args: argparse.Namespace
    config_path: str
    suffix: str
    scenario_name: str
    gmpe_code: str
    input_dir: str
    seed_scenario_dir: str
    seed_gmpe_dir: str
    target_fname: str
    target_path: str
    token_path: Optional[str]

    # ---- scenario & target spectrum ------------------------------------
    mag: float
    depth: float
    epi: float
    vs30: float
    rake: Any
    faulting: Optional[str]   # None = style-of-faulting criterion not applied
    hyp: float
    target_freq: np.ndarray
    target_amp_g: np.ndarray

    # ---- selection budget (waveform files → station pairs) --------------
    min_pairs: int
    max_pairs: int

    # ---- per-event diversity cap ---------------------------------------
    max_per_event: int
    max_chan_per_event: int
    per_event_cap_active: bool = True
    max_applied_mag_range: float = 0.0
    # Enforce the tier magnitude window on the `mw` column (--strict-mw).
    strict_mw: bool = False

    # ---- search / download results -------------------------------------
    all_records: List[Dict[str, Any]] = field(default_factory=list)
    tier_results: List[Dict[str, Any]] = field(default_factory=list)
    applied_tiers: List[Dict[str, Any]] = field(default_factory=list)
    all_peer: List[Dict[str, Any]] = field(default_factory=list)

    # ---- pair selection & scoring results ------------------------------
    selected_stations: Dict[Any, Dict[str, Any]] = field(default_factory=dict)
    scored_pairs: List[Dict[str, Any]] = field(default_factory=list)

    # ---- final outputs --------------------------------------------------
    best_pairs: List[Dict[str, Any]] = field(default_factory=list)
    metadata_rows: List[Dict[str, Any]] = field(default_factory=list)

    # ---- scratch grids & temporary download directory ------------------
    score_freq: Optional[np.ndarray] = None
    valid_mask: Optional[np.ndarray] = None
    tmp: Optional[str] = None


# ---------------------------------------------------------------------------
# Pipeline stages
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    """Parse the command line (returns an ``argparse.Namespace``)."""
    parser = argparse.ArgumentParser(
        description="Download seed accelerograms from ESM and select best matches to GMPE target.\n"
                     "--min-seeds and --max-seeds refer to number of .acc waveform files (not station pairs)."
    )
    parser.add_argument("config", nargs="?",
                        help="Path to config JSON file (optional with --picker-cut)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Only query — preview what would be downloaded")
    parser.add_argument("--local", action="store_true",
                        help="Skip download: read existing seed .acc files from Input{SUFFIX}/ "
                             "instead of querying ESM. Files must follow "
                             "fileNUM_STATION_COMPONENT.acc naming.")
    parser.add_argument("--plot", action="store_true",
                        help="Generate SA comparison figure")
    parser.add_argument("--token-file", type=str, default=DEFAULT_TOKEN_PATH,
                        help="Path to ESM token file (default: ~/.esmtoken)")
    parser.add_argument("--min-seeds", type=int, default=MIN_SEEDS,
                        help=f"Minimum number of .acc waveform files (default {MIN_SEEDS}, "
                             f"i.e. {MIN_SEEDS//2} station pairs)")
    parser.add_argument("--max-seeds", type=int, default=MAX_SEEDS,
                        help=f"Maximum number of .acc waveform files (default {MAX_SEEDS}, "
                             f"i.e. {MAX_SEEDS//2} station pairs)")
    parser.add_argument("--max-per-event", type=int, default=MAX_RECORDS_PER_EVENT,
                        help=f"Maximum station records (pairs) used per event "
                             f"(default {MAX_RECORDS_PER_EVENT} → {MAX_CHANNELS_PER_EVENT} files). "
                             f"Ignored when the magnitude tier is widened.")
    parser.add_argument("--strict-mw", action="store_true",
                        help="Enforce the tier magnitude window on the `mw` column "
                             "client-side. ESM applies min-magnitude/max-magnitude "
                             "to its preferred magnitude, not to `mw`, so without "
                             "this flag records whose `mw` lies far outside the "
                             "intended window are still accepted. Records without "
                             "a usable `mw` are always discarded.")
    parser.add_argument("--style-of-faulting", type=str, default=None,
                        metavar="CODES",
                        help="OPT-IN style-of-faulting filter sent to ESM. "
                             "Accepts SS, NF, TF or a comma combination "
                             "(e.g. SS,NF), or 'auto' to derive it from the "
                             "config rake angle. Default: not applied "
                             "(records of any focal mechanism are accepted).")
    parser.add_argument("--cut-seed", action="store_true",
                        help="Trim every downloaded seed to its strong-motion "
                             "window (Arias intensity between --arias-low and "
                             "--arias-high, extended by --cut-margin-pre / "
                             "--cut-margin-post seconds) and apply the "
                             "baseline correction before the RotD50 scoring "
                             "and before writing the .acc files. A comparison "
                             "figure is saved per pair.")
    parser.add_argument("--arias-low", type=float, default=0.1, metavar="PCT",
                        help="Lower Arias-intensity bound, in percent of the "
                             "final value, used by --cut-seed (default 0.1).")
    parser.add_argument("--arias-high", type=float, default=99.0, metavar="PCT",
                        help="Upper Arias-intensity bound, in percent of the "
                             "final value, used by --cut-seed (default 99).")
    parser.add_argument("--cut-margin-pre", type=float, default=6.0,
                        metavar="SEC",
                        help="Margin [s] added BEFORE the Arias window, "
                             "clipped to the record when not available "
                             "(default 6.0).")
    parser.add_argument("--cut-margin-post", type=float, default=3.0,
                        metavar="SEC",
                        help="Margin [s] added AFTER the Arias window, "
                             "clipped to the record when not available "
                             "(default 3.0).")
    parser.add_argument("--cut-margin", type=float, default=None,
                        metavar="SEC",
                        help="[legacy] single margin used both before and "
                             "after the Arias window; when given it overrides "
                             "--cut-margin-pre/--cut-margin-post.")
    parser.add_argument("--cut-seed-method", choices=("arias", "picker"),
                        default="arias",
                        help="How --cut-seed identifies the window: 'arias' "
                             "(--arias-low/--arias-high, default) or 'picker' "
                             "(Lomax FilterPicker5 C picker via ctypes).")

    # ---- C picker (FilterPicker5) cut windows --------------------------
    picker = parser.add_argument_group(
        "C picker cut windows",
        "Identify cut windows on existing Seed/*/*.ASC records with the "
        "Lomax FilterPicker5 picker (build it first: ./build_picker_lib.sh).")
    picker.add_argument("--picker-cut", action="store_true",
                        help="Standalone mode: read Seed/*/*.ASC, pick each "
                             "horizontal component with FilterPicker5, and "
                             "write cut .acc files + figures + a CSV table. "
                             "The positional config is not needed.")
    picker.add_argument("--seed-root", default="Seed", metavar="DIR",
                        help="Root holding the tier folders (default: Seed, "
                             "falling back to ../Seed).")
    picker.add_argument("--picker-lib", default=None, metavar="PATH",
                        help="Path to libpicker.{dylib,so} "
                             "(default: $PICKER_LIB or src/libpicker.*).")
    picker.add_argument("--pick-pre", type=float, default=5.0, metavar="SEC",
                        help="Seconds kept before the earliest pick (default 5).")
    picker.add_argument("--pick-post", type=float, default=5.0, metavar="SEC",
                        help="Seconds kept after the latest pick (default 5).")
    picker.add_argument("--pick-min-duration", type=float, default=10.0,
                        metavar="SEC",
                        help="Minimum window length [s] (default 10).")
    picker.add_argument("--pick-threshold1", type=float, default=10.0,
                        metavar="X",
                        help="FilterPicker5 threshold1 (default 10).")
    picker.add_argument("--pick-threshold2", type=float, default=10.0,
                        metavar="X",
                        help="FilterPicker5 threshold2 (default 10).")
    picker.add_argument("--pick-filter-window", type=float, default=None,
                        metavar="SEC",
                        help="FilterPicker5 filterWindow (default 300·dt).")
    picker.add_argument("--pick-long-term-window", type=float, default=None,
                        metavar="SEC",
                        help="FilterPicker5 longTermWindow (default 500·dt).")
    picker.add_argument("--pick-tupevt", type=float, default=None,
                        metavar="SEC",
                        help="FilterPicker5 tUpEvent (default 20·dt).")
    picker.add_argument("--pick-fallback", choices=("arias", "whole", "skip"),
                        default="arias",
                        help="Window rule for components with no pick "
                             "(default: arias).")
    picker.add_argument("--pick-limit", type=int, default=0, metavar="N",
                        help="Process at most N NS/EW pairs per tier "
                             "(0 = all).")
    picker.add_argument("--no-picker-figures", action="store_true",
                        help="Do not write the per-pair acc/vel/disp figures.")
    return parser.parse_args(argv)


def build_run_context(args):
    """STEP 1 — read the config, resolve every path and load the target spectrum.

    Returns
    -------
    RunContext
        Fully populated context (all paths created, target spectrum loaded).
    """
    # Resolve token: use default path only if the file actually exists
    token_path = args.token_file
    if not os.path.exists(token_path):
        token_path = None

    # Per-event diversity cap values for this run (CLI override of the constant)
    max_per_event = max(1, args.max_per_event)
    max_chan_per_event = max_per_event * 2

    # ==================================================================
    #  STEP 1 — Parse config & read target spectrum
    # ==================================================================
    print("─" * 70)
    print("STEP 1 ── Parse config & target spectrum")
    print("─" * 70)

    if not os.path.exists(args.config):
        print(f"  ❌ Config not found: {args.config}")
        sys.exit(1)
    with open(args.config) as f:
        config = json.load(f)

    suffix = config.get("SUFFIX", "")
    input_dir = f"Input{suffix}"
    # Extract scenario name and GMPE code from suffix
    # e.g. _Ab2014 → scenario="SCEN", gmpe_code="Ab2014"
    _suffix_parts = suffix.lstrip("_").split("_")
    if len(_suffix_parts) > 1:
        scenario_name = "_".join(_suffix_parts[:-1])
        gmpe_code = _suffix_parts[-1]
    else:
        scenario_name = suffix.lstrip("_")
        gmpe_code = scenario_name
    # Output directories — all under Seed/
    seed_root = "Seed"
    seed_scenario_dir = os.path.join(seed_root, scenario_name)       # original DYNA waveforms
    seed_gmpe_dir = os.path.join(seed_root, f"{scenario_name}_{gmpe_code}")  # GMPE-specific outputs
    target_fname = config.get("TARGET_FILE", f"target{suffix}.tgt")
    target_path = os.path.join(input_dir, target_fname)

    scenario = config.get("SCENARIO", {})
    events = list(scenario.get("events", {}).values())
    if not events:
        print("  ❌ No events in config SCENARIO")
        sys.exit(1)
    ev = events[0]

    mag = float(ev.get("magBT") or ev.get("mag", 0))
    depth = float(ev.get("depthRP3") or ev.get("depth", 0))
    epi = float(ev.get("Epi", 0))
    vs30 = float(scenario.get("Vs30", 800))
    rake = scenario.get("rake")
    # Style of faulting is OPT-IN: no focal-mechanism filter unless the user
    # passes --style-of-faulting.
    faulting = resolve_faulting_filter(args.style_of_faulting, rake)
    # Hypocentral distance of the scenario
    scenario_hyp = math.sqrt(epi**2 + depth**2)

    faulting_desc = (f"style-of-faulting filter: {faulting}" if faulting
                     else "style-of-faulting NOT applied")
    print(f"  Scenario:  M{mag}  depth={depth} km  Epi={epi} km  "
          f"R_hyp={scenario_hyp:.1f} km  Vs30={vs30}  rake={rake}  "
          f"({faulting_desc})")
    print(f"  Config:    {os.path.basename(args.config)}")
    print(f"  Target:    {target_path}")
    print(f"  Waveforms: {input_dir}/  (inputs for rspm09)")
    print(f"  Analysis:  {seed_gmpe_dir}/")
    print(f"  Archive:   {seed_scenario_dir}/")

    # Create output directories
    os.makedirs(seed_gmpe_dir, exist_ok=True)
    os.makedirs(seed_scenario_dir, exist_ok=True)

    if not os.path.exists(target_path):
        print(f"  ❌ Target spectrum file not found: {target_path}")
        print("     Run compute_targetspectra.py first to generate target spectra.")
        sys.exit(1)

    target_freq, target_amp = read_target_spectrum(target_path)
    # target_amp is in g (from GMPE output) → same unit as .acc data
    target_amp_g = target_amp

    # Convert waveform counts to station-pair counts
    min_pairs = (args.min_seeds + 1) // 2   # ceil(min_seeds / 2)
    max_pairs = args.max_seeds // 2          # floor(max_seeds / 2)

    if min_pairs < 1:
        min_pairs = 1
    if max_pairs < min_pairs:
        max_pairs = min_pairs

    print(f"  Target: {args.min_seeds}–{args.max_seeds} waveform files "
          f"= {min_pairs}–{max_pairs} station pairs (HNN+HNE)")

    return RunContext(
        args=args,
        config_path=args.config,
        suffix=suffix,
        scenario_name=scenario_name,
        gmpe_code=gmpe_code,
        input_dir=input_dir,
        seed_scenario_dir=seed_scenario_dir,
        seed_gmpe_dir=seed_gmpe_dir,
        target_fname=target_fname,
        target_path=target_path,
        token_path=token_path,
        mag=mag,
        depth=depth,
        epi=epi,
        vs30=vs30,
        rake=rake,
        faulting=faulting,
        hyp=scenario_hyp,
        target_freq=target_freq,
        target_amp_g=target_amp_g,
        min_pairs=min_pairs,
        max_pairs=max_pairs,
        strict_mw=args.strict_mw,
        max_per_event=max_per_event,
        max_chan_per_event=max_chan_per_event,
    )


def run_local_mode(ctx):
    """LOCAL MODE — re-score the .acc files already present in the Seed dir.

    No network access: the seeds written by a previous run are read back,
    their RotD50 spectra recomputed and compared with the target spectrum.
    """
    args = ctx.args
    mag, vs30 = ctx.mag, ctx.vs30
    input_dir, seed_gmpe_dir = ctx.input_dir, ctx.seed_gmpe_dir
    target_freq, target_amp_g = ctx.target_freq, ctx.target_amp_g
    min_pairs, max_pairs = ctx.min_pairs, ctx.max_pairs

    print("─" * 70)
    print("LOCAL MODE ── Read existing seeds from GMPE output directory")
    print("─" * 70)

    acc_files = sorted([f for f in os.listdir(seed_gmpe_dir)
                        if f.startswith("file") and f.endswith(".acc")])
    if not acc_files:
        print(f"  ❌ No file*.acc found in '{seed_gmpe_dir}/'")
        sys.exit(1)
    print(f"  Found {len(acc_files)} seed files in '{seed_gmpe_dir}/'")

    local_seeds = {}
    for fname in acc_files:
        fpath = os.path.join(seed_gmpe_dir, fname)
        try:
            _t, acc_arr, meta = read_peer_acc(fpath)
        except Exception as e:
            print(f"  ⚠ Skipping {fname}: {e}")
            continue
        stem = os.path.splitext(fname)[0]
        parts = stem.split("_")
        if len(parts) >= 3:
            station = parts[-2]
            channel = parts[-1]
        else:
            print(f"  ⚠ Cannot parse station/channel from {fname}")
            continue
        key = (meta["event_name"], station)
        if key not in local_seeds:
            local_seeds[key] = {"event_name": meta["event_name"],
                                "station": station, "dt": meta["dt"]}
        local_seeds[key][channel] = {"acc": acc_arr, "dt": meta["dt"],
                                     "pga": float(np.max(np.abs(acc_arr)))}

    local_pairs = []
    n_candidates = len(local_seeds)
    print(f"  Scoring {n_candidates} station pairs...")
    for pidx, (key, data) in enumerate(local_seeds.items()):
        if "HNN" not in data or "HNE" not in data:
            continue
        p_ns, p_ew = data["HNN"], data["HNE"]
        if abs(p_ns["dt"] - p_ew["dt"]) > 1e-6 or len(p_ns["acc"]) != len(p_ew["acc"]):
            continue
        # full_output=False → skip sa_ns/sa_ew (not needed for scoring or .tgt)
        rotd50_sa, _, _ = compute_rotd50(
            p_ns["acc"], p_ew["acc"], p_ns["dt"], target_freq, damping=5,
            full_output=False)
        # Ensure RotD50 is on the exact target GMPE frequency grid
        rotd50_sa = interpolate_to_target(target_freq, rotd50_sa, target_freq)
        valid = (target_freq >= FREQ_MIN) & (target_freq <= FREQ_MAX) & (target_amp_g > 0)
        if np.sum(valid) == 0:
            continue
        # Amplitude-matched MSPE (shape only) — weighted score
        mspe_amp, scale, scaled_sa = compute_amplitude_matched_mspe(
            rotd50_sa, target_amp_g, target_freq, valid)
        score_amp = max(0, 100.0 - mspe_amp)
        print(f"  [{pidx+1:>3}/{n_candidates}] {data['station']:<12s}  "
              f"MSPE_amp={mspe_amp:>8.4f}%  Score={score_amp:>6.1f}  "
              f"(α={scale:.4f})")
        local_pairs.append({
            "event_name": data["event_name"], "station": data["station"],
            "magnitude": mag, "distance": 0, "vs30_val": vs30,
            "pga_ns": round(p_ns["pga"], 2), "pga_ew": round(p_ew["pga"], 2),
            "rotd50_mape": mspe_amp,
            "rotd50_sa": rotd50_sa,       # store for .tgt export
            "mspe_amp": mspe_amp,
            "scale": scale,
            "scaled_sa": scaled_sa,
        })

    # Sort by amplitude-matched MSPE (shape agreement)
    local_pairs.sort(key=lambda x: x["mspe_amp"])
    if len(local_pairs) < min_pairs:
        if len(local_pairs) == 0:
            print("\n  ❌ No complete station pairs found. Aborting.")
            sys.exit(1)
        print(f"\n  ⚠ Only {len(local_pairs)} complete pairs ({len(local_pairs)*2} waveforms). "
              f"Requested minimum was {min_pairs} pairs ({args.min_seeds} waveforms).")
        print(f"     → Continuing with {len(local_pairs)} pair(s) that were found.")
    print(f"  Found {len(local_pairs)} station pairs ({len(local_pairs)*2} waveforms)")
    print(f"  MSPE_amp range: [{local_pairs[0]['rotd50_mape']:.2f}% "
          f"– {local_pairs[-1]['rotd50_mape']:.2f}%]")

    meta_rows = []
    for pidx, pair in enumerate(local_pairs):
        meta_rows.append({
            "pair_number": f"P{pidx+1:03d}", "file_ns": "", "file_ew": "",
            "event_name": pair["event_name"], "station": pair["station"],
            "magnitude": pair["magnitude"], "distance_km": 0,
            "vs30": round(pair["vs30_val"]),
            "score": round(max(0, 100.0 - pair["rotd50_mape"]), 1),
            "rotd50_mape_pct": round(pair["rotd50_mape"], 2),
            "score_amp": round(max(0, 100.0 - pair.get("mspe_amp", 0)), 1),
            "mspe_amp_pct": round(pair.get("mspe_amp", 0), 2),
            "scale": round(pair.get("scale", 1.0), 4),
            "pga_ns_g": pair["pga_ns"], "pga_ew_g": pair["pga_ew"],
        })

    # Metadata + comparison → Seed/{scenario}_{gmpe}/ (analysis outputs)
    write_metadata_csv(os.path.join(seed_gmpe_dir, "seeds_metadata.csv"), meta_rows)
    print_summary(meta_rows, filepath=os.path.join(seed_gmpe_dir, "seeds_comparison.txt"))

    # Save RotD50 spectra as .tgt files (only for top N pairs)
    n_pairs_save = min(max_pairs, len(local_pairs))
    print("── Saving RotD50 spectra in .tgt format ──")
    for pair in local_pairs[:n_pairs_save]:
        stn = pair["station"]
        tgt_name = f"rot50_{stn}.tgt"
        tgt_path = os.path.join(seed_gmpe_dir, tgt_name)
        write_tgt_spectrum(tgt_path, stn, target_freq, pair["rotd50_sa"], damping=5)
        print(f"  ✓ {tgt_name}  (MSPE_amp={pair['rotd50_mape']:.2f}%)")
    print(f"  → {n_pairs_save} RotD50 .tgt files saved to '{seed_gmpe_dir}/'")

    print(f"\n  ✅ {len(local_pairs)} pairs ({len(local_pairs)*2} waveforms) "
          f"analysed (Input: {input_dir}/, analysis: {seed_gmpe_dir}/)")


def search_esm(ctx):
    """STEP 2–3 — query the ESM flatfile, broadening the window until enough records.

    The per-event diversity cap is decided here as well, because its
    activation depends on whether the magnitude window had to be widened.
    """
    args = ctx.args
    mag, depth, epi = ctx.mag, ctx.depth, ctx.epi
    vs30, faulting, scenario_hyp = ctx.vs30, ctx.faulting, ctx.hyp
    min_pairs = ctx.min_pairs
    max_per_event, max_chan_per_event = ctx.max_per_event, ctx.max_chan_per_event
    seed_gmpe_dir = ctx.seed_gmpe_dir
    strict_mw = ctx.strict_mw

    print("─" * 70)
    print("STEP 2–3 ── Query ESM flatfile (broadening if needed)")
    print("─" * 70)
    if strict_mw:
        print("  🔒 Strict Mw mode: the tier magnitude window is enforced on "
              "`mw` client-side")
        print("     (ESM applies min/max-magnitude to its preferred magnitude, "
              "not to `mw`)")

    tiers = build_tiers(mag, depth, epi, vs30, faulting)
    all_records = []      # accumulated across tiers with _tier label
    tier_results = []      # capture attempts for report
    applied_tiers = []     # tiers actually executed (regular + conditional)

    def run_tier_search(tier, tier_idx, is_last_tier=False, is_final=False):
        """Query ESM for one tier and accumulate its matching records.

        Returns the number of channel records accumulated so far.
        """
        params = params_from_tier(tier, mag, depth, epi, vs30, faulting)
        print(f"\n  {tier['label']}:")
        print(format_params_short(params))

        records = query_esm_flatfile(params)
        if records is None:
            print("  ⚠ Query failed, trying broader...")
            tier_results.append({"label": tier["label"], "params": params,
                                "n_raw": 0, "n_filtered": 0, "status": "Query failed"})
            return len(all_records)

        # ------------------------------------------------------------------
        # CLIENT-SIDE FILTER: Hypocentral distance
        # Criterion: |R_hyp_record − R_hyp_scenario| ≤ hyp_tolerance
        #   - R_hyp = sqrt(Epi² + Depth²) for the scenario
        #   - hyp_tolerance is tier-dependent: 10 → 20 → 30 km
        #   - Records where R_hyp is missing are excluded
        # This is applied AFTER the API query because ESM's epicentral
        # distance field is only a loose pre-filter; hyp_dist is the
        # physically meaningful distance metric for ground-motion.
        # ------------------------------------------------------------------
        hyp_tol = tier["hyp_tol"]
        mag_lo = mag - tier["mag_range"]
        mag_hi = mag + tier["mag_range"]
        filtered = []
        n_no_mw = 0
        n_out_mw = 0
        for r in records:
            # CRITERION: the moment magnitude is MANDATORY.  Records with a
            # blank/invalid `mw` are discarded here and never reach the
            # ranking (no substitution with the target magnitude).
            mw = record_mw(r)
            if mw is None:
                n_no_mw += 1
                continue
            # OPTIONAL CRITERION (--strict-mw): the tier magnitude window must
            # hold for `mw` itself.  ESM applies min-magnitude/max-magnitude to
            # its own preferred magnitude, not to `mw`, so without this check
            # records well outside the intended window would still be accepted.
            if strict_mw and not (mag_lo <= mw <= mag_hi):
                n_out_mw += 1
                continue
            rhyp = safe_float(r.get("hyp_dist"), default=None)
            if rhyp is not None and abs(rhyp - scenario_hyp) <= hyp_tol:
                # Tag each record with the tier it came from (for tiered scoring)
                r["_tier"] = tier_idx
                r["_tier_label"] = tier["label"]
                r["_mw"] = mw
                filtered.append(r)

        # Avoid duplicates: only add records whose (esm_event_id, station_code) are new
        existing_ids = {(r.get("esm_event_id", ""), r.get("station_code", ""))
                       for r in all_records}
        n_new = 0
        for r in filtered:
            rid = (r.get("esm_event_id", ""), r.get("station_code", ""))
            if rid not in existing_ids:
                existing_ids.add(rid)
                all_records.append(r)
                n_new += 1

        msg = (f"  → {len(filtered)} channel records within "
               f"R_hyp={scenario_hyp:.0f}±{hyp_tol} km"
               f"  ({n_new} new, accumulated {len(all_records)})")
        if n_no_mw:
            msg += f"  [{n_no_mw} without Mw discarded]"
        if n_out_mw:
            msg += (f"  [{n_out_mw} with Mw outside "
                    f"{mag_lo:.2f}–{mag_hi:.2f} discarded]")
        print(msg)

        tier_results.append({"label": tier["label"], "params": params,
                            "n_raw": len(records), "n_filtered": len(filtered),
                            "n_no_mw": n_no_mw, "n_out_mw": n_out_mw,
                            "mag_window": (mag_lo, mag_hi),
                            "hyp_tol": hyp_tol, "scenario_hyp": scenario_hyp,
                            "status": "✅ Enough" if len(all_records) >= args.min_seeds else "⚠ Broadening"})

        if len(all_records) >= args.min_seeds:
            print(f"  ✅ Enough channels ({len(all_records)}) for ≥{args.min_seeds} waveforms")
            return len(all_records)

        n_wave = len(all_records) // 2 * 2
        print(f"     ({len(records)} in epicentral pre-filter, {len(all_records)} accumulated)")
        # The conditional ±2.0 magnitude tier is still pending when too few
        # waveforms were retrieved (< LOW_COUNT_WAVEFORM_THRESHOLD).
        extreme_pending = len(all_records) < LOW_COUNT_WAVEFORM_THRESHOLD
        if is_final or (is_last_tier and not extreme_pending):
            print(f"  ⚠ Only ~{n_wave} waveforms — below requested minimum ({args.min_seeds}). "
                  f"Continuing with what is available.")
        else:
            print(f"  ⚠ Only enough for ~{n_wave} waveforms "
                  f"(need ≥{args.min_seeds} waveforms = {min_pairs} pairs), broadening...")
        return len(all_records)

    for tier_idx, tier in enumerate(tiers):
        applied_tiers.append(tier)
        if run_tier_search(tier, tier_idx,
                           is_last_tier=(tier is tiers[-1])) >= args.min_seeds:
            break

    # ==================================================================
    #  CONDITIONAL EXTREME TIER — magnitude ±2.0
    #  GUARD: applied ONLY and IF ONLY the number of retrieved waveforms
    #  is lower than LOW_COUNT_WAVEFORM_THRESHOLD (10).  It is never used
    #  otherwise, and it never replaces the regular tiers above.
    # ==================================================================
    n_retrieved_waveforms = len(all_records) // 2 * 2
    if (n_retrieved_waveforms < LOW_COUNT_WAVEFORM_THRESHOLD
            and len(all_records) < args.min_seeds):
        print(f"\n  ⚠ Only {n_retrieved_waveforms} waveforms retrieved "
              f"(< {LOW_COUNT_WAVEFORM_THRESHOLD}): applying conditional "
              f"magnitude tier ±{EXTREME_MAG_RANGE}.")
        extreme_tier = build_extreme_tier()
        applied_tiers.append(extreme_tier)
        run_tier_search(extreme_tier, len(tiers), is_final=True)

    # ==================================================================
    #  PER-EVENT DIVERSITY CAP — max max_per_event station records per event
    #  (= 2×max_per_event waveform files, HNN + HNE each; default 3/6).
    #
    #  RELAXATION RULE (identical to the Tier-4 magnitude widening):
    #  the cap is enforced ONLY if the tight search (Tiers 0–3, i.e.
    #  mag_range = ±0.5) already produced >= min_seeds records.  If the
    #  magnitude window had to be widened (Tier 4 ±1.0 or Tier 5 ±2.0),
    #  the cap is dropped so that the widened search can still reach the
    #  requested number of records.
    # ==================================================================
    max_applied_mag_range = max(t.get("mag_range", 0) for t in applied_tiers)
    mag_relaxed = max_applied_mag_range > TIGHT_MAG_RANGE
    per_event_cap_active = not mag_relaxed
    if per_event_cap_active:
        print(f"\n  🔒 Per-event cap active: ≤{max_per_event} station "
              f"records (≤{max_chan_per_event} waveform files) per event — "
              f"Tiers 0–3 met the minimum ({args.min_seeds} records)")
    else:
        print(f"\n  🔓 Per-event cap RELAXED (magnitude widened to ±{max_applied_mag_range:.1f}): "
              f"no limit on records per event")

    if len(all_records) < args.min_seeds:
        n = len(all_records)
        n_wave = n // 2 * 2
        if n == 0:
            print("\n  ❌ No records found after all broadening — nothing to download.")
            sys.exit(1)
        print(f"\n  ⚠ Only {n} channel records = ~{n_wave} waveforms after all broadening.")
        print(f"     Requested minimum was {args.min_seeds} waveforms ({min_pairs} pairs).")
        print(f"     → Continuing with the {n_wave} waveforms that were found.")
        # Adjust min_pairs to whatever we actually have
        min_pairs = n_wave // 2
        if min_pairs < 1:
            print("  ❌ Not enough records to form even one station pair. Aborting.")
            sys.exit(1)

    # ==================================================================
    #  Save tiered search history to CSV
    # ==================================================================
    tier_csv = os.path.join(seed_gmpe_dir, "tier_search_history.csv")
    try:
        with open(tier_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=[
                "tier", "mag_min", "mag_max", "depth_min", "depth_max",
                "epi_min", "epi_max", "vs30_min", "vs30_max",
                "hyp_tol_km", "scenario_Rhyp_km",
                "raw_records", "no_mw_records", "out_of_window_mw_records",
                "filtered_records", "status"
            ])
            w.writeheader()
            for tr in tier_results:
                p = tr["params"]
                row = {
                    "tier": tr["label"],
                    "mag_min": p.get("min-magnitude", ""),
                    "mag_max": p.get("max-magnitude", ""),
                    "depth_min": p.get("min-event-depth", ""),
                    "depth_max": p.get("max-event-depth", ""),
                    "epi_min": p.get("min-epicentral-distance", ""),
                    "epi_max": p.get("max-epicentral-distance", ""),
                    "vs30_min": p.get("min-vs30", ""),
                    "vs30_max": p.get("max-vs30", ""),
                    "hyp_tol_km": tr.get("hyp_tol", ""),
                    "scenario_Rhyp_km": f"{tr.get('scenario_hyp', scenario_hyp):.1f}",
                    "raw_records": tr["n_raw"],
                    "no_mw_records": tr.get("n_no_mw", 0),
                    "out_of_window_mw_records": tr.get("n_out_mw", 0),
                    "filtered_records": tr["n_filtered"],
                    "status": tr["status"],
                }
                w.writerow(row)
        print(f"  ✓ Tier search history: {tier_csv}")
    except Exception as e:
        print(f"  ⚠ Could not write tier CSV: {e}")

    # Hand the search results (and the possibly reduced budget) to the next stage
    ctx.all_records = all_records
    ctx.tier_results = tier_results
    ctx.applied_tiers = applied_tiers
    ctx.per_event_cap_active = per_event_cap_active
    ctx.max_applied_mag_range = max_applied_mag_range
    ctx.min_pairs = min_pairs


def select_records(ctx):
    """STEP 2b — rank the accepted records and pick the download short-list.

    Records are ordered by tier first (tightest window first), then by the
    composite proximity score ``|ΔM| + |ΔR_hyp| / 50``; the per-event
    diversity cap is applied on top when it is active.

    Returns
    -------
    (selected, event_stations)
        The short-listed channel records, plus the same records grouped by
        event id for the downloader.
    """
    args = ctx.args
    mag, scenario_hyp = ctx.mag, ctx.hyp
    max_per_event, max_chan_per_event = ctx.max_per_event, ctx.max_chan_per_event
    per_event_cap_active = ctx.per_event_cap_active
    all_records = ctx.all_records

    # ==================================================================
    #  STEP 2b — Parse & sort records
    #  CRITERION: Composite proximity score
    #  ───────────────────────────────────────────────────────────────
    #  After collecting all records that pass the tiered filters, they
    #  are sorted by a COMPOSITE PROXIMITY TO TARGET SCORE:
    #
    #      score = |M_record − M_target| + |R_hyp_record − R_hyp_target| / 50
    #
    #  Rationale:
    #    - Magnitude difference is weighted 1:1 (primary driver of GMPE)
    #    - Hypocentral distance difference is normalised by 50 km so that
    #      a 50 km distance mismatch penalises the same as a 1-unit mag
    #      mismatch
    #    - Lower score = closer to target scenario
    #
    #  The top max_seeds × 2 records (i.e. enough to form max_seeds
    #  waveform files assuming both horizontal components are available)
    #  are selected for download, subject to the per-event diversity cap
    #  (max_per_event station records per event when it is active).
    # ==================================================================
    print("\n── Sorting and selecting records ──")

    # Mw is MANDATORY: records without a usable Mw were already discarded in
    # search_esm(); drop any that slipped through instead of inventing a value.
    n_no_mw = sum(1 for r in all_records
                  if (r.get("_mw") or record_mw(r)) is None)
    if n_no_mw:
        print(f"  ⚠ Dropping {n_no_mw} record(s) without Mw")
        all_records = [r for r in all_records
                       if (r.get("_mw") or record_mw(r)) is not None]
        ctx.all_records = all_records

    for r in all_records:
        r["_mag"] = r.get("_mw") or record_mw(r)
        r["_hyp"] = safe_float(r.get("hyp_dist"), default=scenario_hyp + 999)
        # prefer preferred_vs30_m_s, fallback vs30_m_s
        vs30_val = r.get("preferred_vs30_m_s") or r.get("vs30_m_s")
        r["_vs30"] = safe_float(vs30_val)
        r["_pga"] = safe_float(r.get("rotd50_pga"))
        r["_mag_diff"] = abs(r["_mag"] - mag)
        r["_hyp_diff"] = abs(r["_hyp"] - scenario_hyp)

    # Sort by tier (tightest first), then by composite proximity score
    all_records.sort(key=lambda r: (r.get("_tier", 99), r["_mag_diff"] + r["_hyp_diff"] / 50.0))

    # Apply the per-event diversity cap to the download short-list.  When the
    # cap is active at most max_per_event distinct stations are taken
    # from each event — keeping all their channel rows, i.e. ~2×max_per_event
    # files (HNN + HNE each) — so a station is never left with a single component.
    selected = cap_per_event(
        all_records,
        event_key=lambda r: r.get("esm_event_id", ""),
        item_key=lambda r: r.get("station_code", ""),
        cap=max_per_event if per_event_cap_active else None,
        total_limit=args.max_seeds * 2,
    )
    n_selected_events = len({r.get("esm_event_id", "") for r in selected})
    print(f"  Selected {len(selected)} channel records "
          f"→ up to {len(selected)//2*2} waveform files "
          f"({n_selected_events} events)")
    if per_event_cap_active:
        print(f"  🔒 Per-event cap enforced: ≤{max_per_event} station "
              f"records (≤{max_chan_per_event} files) per event")

    # Group by event ID + station for efficient download
    event_stations = {}
    for r in selected:
        eid = r.get("esm_event_id", "")
        stn = r.get("station_code", "")
        if eid not in event_stations:
            event_stations[eid] = {"stations": set(), "records": [], "event_name": r.get("event_source_name", "")}
        event_stations[eid]["stations"].add(stn)
        event_stations[eid]["records"].append(r)

    print(f"  → {len(event_stations)} unique events")

    return selected, event_stations


def print_dry_run(selected, event_stations):
    """Preview the download plan without performing any ESM request."""
    print("\n" + "=" * 70)
    print("🔍  DRY RUN —  No downloads performed")
    print("=" * 70)
    for eid, info in sorted(event_stations.items()):
        stns = sorted(info["stations"])
        print(f"\n  Event {eid}  ({info['event_name']})")
        print(f"    Stations ({len(stns)}): {', '.join(stns[:8])}")
        if len(stns) > 8:
            print(f"      ... and {len(stns)-8} more")
        print(f"    Records: {len(info['records'])}")
    print(f"\n  Total: {len(selected)} channel records across {len(event_stations)} unique events")
    print(f"  Would create up to {len(selected)} .acc waveform files (paired by station)")
    print("\n  Run without --dry-run to download.")


def acquire_waveforms(ctx, selected, event_stations):
    """STEP 4 — read the local archive and download whatever is missing.

    Returns
    -------
    list
        Every available horizontal component (``all_peer``); the temporary
        directory used for the conversion is stored on ``ctx.tmp`` so that
        the caller can clean it up.
    """
    mag, scenario_hyp, vs30 = ctx.mag, ctx.hyp, ctx.vs30
    input_dir, seed_scenario_dir = ctx.input_dir, ctx.seed_scenario_dir
    all_records = ctx.all_records

    # ==================================================================
    #  STEP 4 — Obtain waveforms (local + download missing)
    # ==================================================================
    print("─" * 70)
    print("STEP 4 ── Obtain waveforms (local archive + ESM download)")
    print("─" * 70)

    os.makedirs(input_dir, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="esm_dl_")

    all_peer = []  # list of dicts: peer_filename, event_name, station, channel, acc, dt, pga

    # ---- Build set of allowed (event, station) from tiered search results ----
    allowed_stations = set()
    for r in selected:
        eid = r.get("esm_event_id", "")
        stn = r.get("station_code", "")
        if eid and stn:
            allowed_stations.add((eid, stn))
    print(f"     Tier-filtered: {len(allowed_stations)} (event, station) pairs")

    # Map ESM event id → human-readable source name (used when an archived
    # DYNA header has no EVENT_NAME, e.g. "EVENT_NAME: None").
    eid_to_name = {
        r.get("esm_event_id", ""): r.get("event_source_name", "")
        for r in all_records if r.get("esm_event_id")
    }
    # Flatfile metadata keyed by (event id, station), used to fill fields that
    # archived DYNA headers leave empty (notably Vs30) so that the local-archive
    # and fresh-download paths produce identical record metadata.
    rec_meta = {}
    for r in all_records:
        _eid = r.get("esm_event_id", "")
        _stn = r.get("station_code", "")
        if _eid and _stn:
            rec_meta[(_eid, _stn)] = r

    # ---- 4a. Read existing waveforms from Seed_scenario archive ----
    covered_stations = set()  # (event, station) already obtained locally
    if os.path.isdir(seed_scenario_dir):
        local_files = sorted(
            os.path.join(seed_scenario_dir, f)
            for f in os.listdir(seed_scenario_dir)
            if os.path.splitext(f)[1].lower() in (".txt", ".asc", ".dat", ".acc")
        )
        if local_files:
            print(f"\n  📂 Found {len(local_files)} existing file(s) in '{seed_scenario_dir}/'")
            print("     → Reading locally (applying tier filters)...")
            n_skipped = 0
            for fpath in local_files:
                with open(fpath, "rb") as fh:
                    raw = fh.read()
                parsed = parse_dyna_ascii(raw)
                if parsed is None:
                    continue
                # Convert to g if the header declares a different unit
                factor = units_to_g_factor(parsed.get("units", ""))
                if factor != 1.0:
                    parsed["ns_data"] = parsed["ns_data"] / factor
                    parsed["ew_data"] = parsed["ew_data"] / factor
                    parsed["ud_data"] = parsed["ud_data"] / factor
                # ---- Event identity ----
                # Prefer the DYNA header EVENT_ID (this equals the ESM
                # esm_event_id used in allowed_stations).  Fall back to the
                # id embedded in the file name:
                #   {NET}.{STN}.{LOC}.{CH}.D.{EVENT_ID}.ACC.MP.ASC  →  [-4]
                # Keeping the true event id is essential: otherwise every
                # archived record collapses into one ("LOCAL", station) group,
                # so several events recorded at the same station are merged
                # into a single pair (and the extra events are silently lost).
                ev_id = (parsed.get("event_id") or "").strip()
                if not ev_id:
                    fparts = os.path.basename(fpath).split(".")
                    if len(fparts) >= 4 and fparts[-1].lower() in ("asc", "txt", "dat", "acc"):
                        ev_id = fparts[-4]
                ev_name = (parsed.get("event_name") or "").strip()
                if not ev_name or ev_name.lower() in ("none", "nan", "unknown"):
                    ev_name = eid_to_name.get(ev_id, "") or ev_id or "Local"
                ev = ev_id or "LOCAL"
                stn = parsed["station"] or "UNK"
                # Apply tier filter on the EXACT (event, station) pair when the
                # event id is known; fall back to station-only matching only
                # for legacy archives without an event id.
                if allowed_stations:
                    if ev_id:
                        if (ev_id, stn) not in allowed_stations:
                            n_skipped += 1
                            continue
                    elif not any(s == stn for _, s in allowed_stations):
                        n_skipped += 1
                        continue
                dt_val = parsed["dt"]
                fname_upper = os.path.basename(fpath).upper()
                ns_data = parsed["ns_data"]
                ew_data = parsed["ew_data"]
                has_multi = np.any(np.abs(ew_data) > 1e-10) or len(np.unique(ew_data)) > 1
                # Build same meta_extras as convert_esm_zip_to_peer from the DYNA header
                local_meta = {
                    "magnitude": parsed.get("magnitude"),
                    "distance": parsed.get("hyp_dist") or parsed.get("epi_dist"),
                    "vs30_val": parsed.get("vs30"),
                    "depth": parsed.get("depth"),
                    "source_event": ev,          # real event id (== esm_event_id)
                    "source": "LOCAL",
                }
                if has_multi:
                    all_peer.append({"peer_filename": os.path.basename(fpath) + "_HNN.acc",
                                     "event_name": ev_name, "station": stn, "channel": "HNN",
                                     "acc": ns_data, "dt": dt_val,
                                     "pga": float(np.max(np.abs(ns_data))),
                                     **local_meta})
                    all_peer.append({"peer_filename": os.path.basename(fpath) + "_HNE.acc",
                                     "event_name": ev_name, "station": stn, "channel": "HNE",
                                     "acc": ew_data, "dt": dt_val,
                                     "pga": float(np.max(np.abs(ew_data))),
                                     **local_meta})
                else:
                    if "HNE" in fname_upper or "EW" in fname_upper:
                        channel, acc_data = "HNE", ns_data
                    elif "HNN" in fname_upper or "NS" in fname_upper:
                        channel, acc_data = "HNN", ns_data
                    elif "HNZ" in fname_upper or "UD" in fname_upper or "Z" in fname_upper:
                        continue
                    else:
                        channel, acc_data = "HNN", ns_data
                    all_peer.append({"peer_filename": f"{os.path.basename(fpath)}_{channel}.acc",
                                     "event_name": ev_name, "station": stn, "channel": channel,
                                     "acc": acc_data, "dt": dt_val,
                                     "pga": float(np.max(np.abs(acc_data))),
                                     **local_meta})
                # Mark this exact (event, station) pair as covered, so the
                # downloader is not asked for it again — and, crucially, so it
                # does NOT suppress other events recorded at the same station.
                if ev_id:
                    covered_stations.add((ev_id, stn))
                else:
                    for aeid, astn in allowed_stations:
                        if astn == stn:
                            covered_stations.add((aeid, stn))
            if n_skipped > 0:
                print(f"     (skipped {n_skipped} files not matching tier filters)")
            # Tag local entries with metadata from the file headers.
            # NOTE: source_event already holds the real event id; do NOT
            # overwrite it with "LOCAL", otherwise all events recorded at the
            # same station collapse into one group downstream.
            for r in all_peer:
                _rm = rec_meta.get((r.get("source_event"), r.get("station")), {})
                # Use values from the DYNA file header when available,
                # otherwise fall back to the flatfile record, then scenario.
                if r.get("magnitude") is None:
                    # No Mw in the DYNA header and none in the flatfile: keep
                    # it unset so the pair is discarded (never assume the
                    # target magnitude).
                    r["magnitude"] = safe_float(_rm.get("mw"), default=None)
                if r.get("distance") is None:
                    r["distance"] = safe_float(_rm.get("hyp_dist"), scenario_hyp)
                if r.get("vs30_val") is None:
                    _vs30 = _rm.get("preferred_vs30_m_s") or _rm.get("vs30_m_s")
                    r["vs30_val"] = safe_float(_vs30, vs30) if _vs30 else vs30
                if not r.get("event_name", "").strip():
                    r["event_name"] = "Local"
            print(f"     → {len(all_peer)} component files read from local archive")
    else:
        os.makedirs(seed_scenario_dir, exist_ok=True)

    # ---- 4b. Download the stations missing from the local archive ----
    all_peer.extend(download_missing_stations(
        ctx, event_stations, covered_stations, allowed_stations, tmp))

    n_local = sum(1 for p in all_peer if p.get("source") == "LOCAL")
    n_dl = len(all_peer) - n_local
    parts = []
    if n_local:
        parts.append(f"{n_local} from local archive")
    if n_dl:
        parts.append(f"{n_dl} downloaded from ESM")
    print(f"\n  📦 Total: {len(all_peer)} component files ({', '.join(parts)})")

    if not all_peer:
        print("  ❌ No waveform files obtained. Aborting.")
        shutil.rmtree(tmp, ignore_errors=True)
        sys.exit(1)

    ctx.all_peer = all_peer
    ctx.tmp = tmp
    return all_peer


def download_missing_stations(ctx, event_stations, covered_stations,
                              allowed_stations, tmp):
    """Download and convert every (event, station) absent from the archive.

    Runs one request per station so that a single failing station cannot
    discard an entire event; each successful ZIP is also copied verbatim to
    ``Seed/{scenario}/`` as a local cache for the next run.
    """
    mag, vs30 = ctx.mag, ctx.vs30
    seed_scenario_dir = ctx.seed_scenario_dir
    token_path = ctx.token_path

    # Build a flat list of (event_id, station, event_name) to download one by one
    dl_jobs = []
    for eid, info in sorted(event_stations.items()):
        for stn in sorted(info["stations"]):
            if (eid, stn) not in covered_stations:
                dl_jobs.append((eid, stn, info["event_name"]))
    n_jobs = len(dl_jobs)

    downloaded = []
    for jidx, (eid, stn, ev_name) in enumerate(dl_jobs):
        print(f"\n  [{jidx+1}/{n_jobs}] {ev_name} / {stn}")

        zip_data = download_esm_waveform(eid, stations=[stn], token_file=token_path)

        if zip_data is None:
            print("      ⚠ Download failed, skipping")
            continue

        results = convert_esm_zip_to_peer(zip_data, tmp, event_name=ev_name)
        if not results:
            print("      ⚠ No parsable files in ZIP")
            continue

        # Keep only the station we requested (safety check)
        results = [r for r in results if r["station"] == stn]
        if not results:
            print("      ⚠ Requested station not in ZIP")
            continue

        # Re‑apply tier filter
        results = [r for r in results if (eid, r["station"]) in allowed_stations]
        if not results:
            print("      ⚠ Station not in tier results")
            continue

        # ---- Save original waveform files to Seed_scenario archive ----
        try:
            with zipfile.ZipFile(io.BytesIO(zip_data)) as z:
                for orig_name in z.namelist():
                    ext = os.path.splitext(orig_name)[1].lower()
                    if ext in (".txt", ".asc", ".dat", ".acc"):
                        os.makedirs(seed_scenario_dir, exist_ok=True)
                        z.extract(orig_name, seed_scenario_dir)
                        print(f"      📦 Archived: {orig_name}")
        except Exception:
            pass

        # Tag results with metadata from flatfile
        eid_records = event_stations.get(eid, {}).get("records", [])
        for r in results:
            r["source_event"] = eid
            r["source"] = "ESM"
            # Keep header values when available, fill flatfile values as fallback
            if r.get("magnitude") is None:
                stn_records = [rec for rec in eid_records
                               if rec.get("station_code", "") == stn]
                if stn_records:
                    rec = stn_records[0]
                    r["magnitude"] = safe_float(rec.get("mw"), default=None)
                    r["distance"] = safe_float(rec.get("hyp_dist"), 999)
                    vs30_v = rec.get("preferred_vs30_m_s") or rec.get("vs30_m_s")
                    r["vs30_val"] = safe_float(vs30_v)
                else:
                    # Unknown magnitude: leave it unset so the pair is
                    # discarded downstream (never substitute the target Mw).
                    r["magnitude"] = None
                    r["distance"] = 999
                    r["vs30_val"] = vs30

        # Ensure event_name is populated (fall back to source_event)
        for r in results:
            if not r.get("event_name", "").strip():
                r["event_name"] = eid
        downloaded.extend(results)
        print(f"      ✓ {len(results)} component files")

    return downloaded


# ---------------------------------------------------------------------------
# Optional seed trimming (--cut-seed)
# ---------------------------------------------------------------------------

G_CM_S2 = 980.665   # 1 g expressed in cm/s²


def arias_cumulative(acc_g, dt):
    """Cumulative Arias intensity [cm/s] of an acceleration given in g.

    ``IA(t) = (π / 2g) ∫₀ᵗ a(τ)² dτ`` with the acceleration taken in cm/s²,
    which is the unit convention used by :mod:`signal_analysis`.
    """
    a = np.asarray(acc_g, dtype=float) * G_CM_S2
    if a.size == 0:
        return np.zeros(0), 0.0
    ia = np.cumsum(a * a) * float(dt) * (np.pi / (2.0 * G_CM_S2))
    return ia, float(ia[-1])


def arias_window(acc_g, dt, low_pct, high_pct, margin_pre_s, margin_post_s):
    """Sample range ``[i0, i1)`` between *low_pct* and *high_pct* of final IA.

    ``margin_pre_s`` seconds are added before the window and ``margin_post_s``
    seconds after it; each margin is applied only where the record allows it
    ("if available").  Returns ``(i0, i1)``.
    """
    ia, ia_total = arias_cumulative(acc_g, dt)
    n = len(ia)
    if n == 0 or ia_total <= 0.0:
        return 0, n
    i_lo = int(np.searchsorted(ia, low_pct / 100.0 * ia_total, side="left"))
    i_hi = int(np.searchsorted(ia, high_pct / 100.0 * ia_total, side="left"))
    pad_pre = int(round(float(margin_pre_s) / float(dt)))
    pad_post = int(round(float(margin_post_s) / float(dt)))
    i0 = max(0, i_lo - pad_pre)
    i1 = min(n, i_hi + 1 + pad_post)
    if i1 <= i0:            # degenerate IA curve: keep the whole record
        return 0, n
    return i0, i1


def baseline_correct_seed(acc_g, dt, fmin=0.1):
    """Baseline-corrected ``(time, acc, vel, disp)`` of a record given in g.

    The correction is the one of ``signal_analysis.mytools.baseline``
    (bandpass, double integration, detrend + taper, acceleration recomputed
    from the corrected displacement).  ``baseline`` returns arrays of
    slightly different lengths (each integration loses one sample), so all
    four outputs are trimmed to their common length.  Returned units:
    acc [g], vel [cm/s], disp [cm].
    """
    acc_cm = np.asarray(acc_g, dtype=float) * G_CM_S2
    time = np.arange(len(acc_cm), dtype=float) * float(dt)
    tempo, acc_bc, vel_bc, spo_bc, _fminu, _fmaxu = _sa_tool.baseline(
        acc_cm, time, const=1.0, fmin=fmin, coswin=0.25)
    n = min(len(tempo), len(acc_bc), len(vel_bc), len(spo_bc))
    return (np.asarray(tempo[:n]),
            np.asarray(acc_bc[:n]) / G_CM_S2,
            np.asarray(vel_bc[:n]),
            np.asarray(spo_bc[:n]))


def _safe_name(text):
    """Filename-safe version of an event id / station name."""
    return "".join(c if (c.isalnum() or c in "-_") else "_" for c in str(text))


def plot_seed_cut(plt, ctx, comps, low, high, margin_pre, margin_post):
    """One figure per station pair: original vs cut acc/vel/disp (NS and EW).

    Columns are the two horizontal components, rows are acceleration [cm/s²],
    velocity [cm/s] and displacement [cm].  The original record and the cut +
    baseline-corrected one are overlaid; dashed lines mark the cut window.
    """
    ev_name = comps[0].get("event_name") or comps[0].get("source_event")
    ev_id = comps[0].get("source_event")
    stn = comps[0]["station"]

    fig, axes = plt.subplots(3, 2, figsize=(15, 10), sharex="col")
    rows = (("acc", r"Acceleration [cm/s$^2$]"),
            ("vel", "Velocity [cm/s]"),
            ("spo", "Displacement [cm]"))
    plotted = False

    for col, chan in enumerate(("HNN", "HNE")):
        p = next((q for q in comps if q["channel"] == chan), None)
        if p is None or "acc_raw" not in p or "acc_cut_index" not in p:
            for row in range(3):
                axes[row, col].set_visible(False)
            continue

        dt = float(p["dt"])
        raw = p["acc_raw"]
        i0, i1 = p["acc_cut_index"]

        t_o, acc_o, vel_o, disp_o = baseline_correct_seed(raw, dt)
        t_c, acc_c, vel_c, disp_c = baseline_correct_seed(raw[i0:i1], dt)
        t_c = t_c + i0 * dt

        series_o = {"acc": acc_o * G_CM_S2, "vel": vel_o, "spo": disp_o}
        series_c = {"acc": acc_c * G_CM_S2, "vel": vel_c, "spo": disp_c}
        color = "tab:red" if chan == "HNN" else "tab:blue"

        for row, (key, ylabel) in enumerate(rows):
            ax = axes[row, col]
            ax.plot(t_o, series_o[key], color="0.6", lw=0.8, label="original")
            ax.plot(t_c, series_c[key], color=color, lw=1.0,
                    label="cut + baseline")
            ax.axvline(i0 * dt, color="k", ls="--", lw=0.8)
            ax.axvline(i1 * dt, color="k", ls="--", lw=0.8)
            ax.grid(alpha=0.3)
            if row == 0:
                ax.set_title(f"{chan}  ({'NS' if chan == 'HNN' else 'EW'})")
                ax.legend(fontsize=9, loc="upper right")
            if col == 0:
                ax.set_ylabel(ylabel)
            if row == 2:
                ax.set_xlabel("Time [s]")
        plotted = True

    fig.suptitle(f"Seed cut — {ev_name} / {stn}  "
                 f"(Arias {low:g}%–{high:g}%, "
                 f"margins {margin_pre:g} s before / {margin_post:g} s after)",
                 fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))

    fig_dir = os.path.join(f"Figures{ctx.suffix}", "SeedCut")
    os.makedirs(fig_dir, exist_ok=True)
    path = os.path.join(
        fig_dir, f"seedcut_{_safe_name(stn)}_{_safe_name(ev_id)}.png")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path if plotted else None


def cut_seeds(ctx):
    """STEP 4b (optional, ``--cut-seed``) — trim seeds and correct the baseline.

    For every station pair found in ``ctx.all_peer``:

      * the Arias intensity of each horizontal component is computed on the
        record as downloaded;
      * the strong-motion window is the union of the NS and EW ranges between
        ``--arias-low`` and ``--arias-high`` percent of the final IA, widened
        by ``--cut-margin-pre`` seconds before and ``--cut-margin-post``
        seconds after, and clipped to the record when a margin is not
        available;
      * both components are cut on that common window and baseline-corrected;
      * the shortened, corrected components replace the raw ones, so the
        RotD50 scoring *and* the saved ``fileNNN_*.acc`` use them;
      * one comparison figure per pair is written to
        ``Figures{SUFFIX}/SeedCut/``.
    """
    args = ctx.args
    all_peer = ctx.all_peer
    suffix = ctx.suffix
    low = float(args.arias_low)
    high = float(args.arias_high)
    margin_pre = float(getattr(args, "cut_margin_pre", 6.0))
    margin_post = float(getattr(args, "cut_margin_post", 3.0))
    legacy_margin = getattr(args, "cut_margin", None)
    if legacy_margin is not None:      # --cut-margin overrides both sides
        margin_pre = margin_post = float(legacy_margin)

    if not (0.0 <= low < high <= 100.0):
        print(f"  ❌ --arias-low/--arias-high must satisfy 0 ≤ low < high ≤ 100 "
              f"(got {low:g} / {high:g})")
        sys.exit(1)
    if margin_pre < 0 or margin_post < 0:
        print(f"  ❌ --cut-margin-pre/--cut-margin-post must be ≥ 0 "
              f"(got {margin_pre:g} / {margin_post:g})")
        sys.exit(1)

    print("─" * 70)
    print("STEP 4b ── Cut seeds to the strong-motion window + baseline correction")
    print("─" * 70)
    use_picker = getattr(args, "cut_seed_method", "arias") == "picker"
    if use_picker:
        try:
            load_picker_library(getattr(args, "picker_lib", None))
        except Exception as exc:
            print(f"  ❌ {exc}")
            sys.exit(1)
        print(f"  Window: FilterPicker5 picks −{margin_pre:g} s / "
              f"+{margin_post:g} s  ({_PICKER_LIB['path']})")
    else:
        print(f"  Arias window: {low:g}% → {high:g}% of final value, "
              f"margins {margin_pre:g} s before / {margin_post:g} s after")
    picker_kwargs = {
        "filter_window": getattr(args, "pick_filter_window", None),
        "long_term_window": getattr(args, "pick_long_term_window", None),
        "threshold1": getattr(args, "pick_threshold1", 10.0),
        "threshold2": getattr(args, "pick_threshold2", 10.0),
        "t_up_event": getattr(args, "pick_tupevt", None),
    }

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        plt = None

    groups = defaultdict(list)
    for p in all_peer:
        groups[(p.get("source_event"), p["station"])].append(p)

    n_pairs = 0
    n_files = 0
    n_figs = 0
    for (_ev_id, stn), comps in sorted(
            groups.items(), key=lambda kv: (kv[0][1], str(kv[0][0]))):
        dt_ref = float(comps[0].get("dt", 0.0)) or 1.0
        windows = {}
        lengths = {}
        for p in comps:
            acc = np.asarray(p.get("acc", []), dtype=float)
            lengths[p["channel"]] = len(acc)
            if len(acc) < 4 or not p.get("dt"):
                continue
            if use_picker:
                win = picker_cut_window(
                    acc, float(p["dt"]), margin_pre, margin_post,
                    fallback=getattr(args, "pick_fallback", "arias"),
                    arias_low=low, arias_high=high,
                    picker_kwargs=picker_kwargs)
                if win is not None:
                    windows[p["channel"]] = (win["i0"], win["i1"])
                    p["picks"] = win["picks"]
            else:
                windows[p["channel"]] = arias_window(
                    acc, float(p["dt"]), low, high, margin_pre, margin_post)
        if not windows:
            continue

        i0 = min(w[0] for w in windows.values())
        i1 = max(w[1] for w in windows.values())
        ref_len = max(lengths.values())

        cut_any = False
        for p in comps:
            acc = np.asarray(p.get("acc", []), dtype=float)
            if len(acc) < 4 or p["channel"] not in windows:
                continue
            i1c = min(i1, len(acc))
            if i1c - i0 < 4:
                print(f"  ⚠ {stn}/{p['channel']}: Arias window too short — "
                      f"component kept unchanged")
                continue
            raw = acc.copy()
            _t, acc_bc, _v, _d = baseline_correct_seed(
                raw[i0:i1c], float(p["dt"]))
            p["acc_raw"] = raw
            p["acc_cut_index"] = (i0, i1c)
            p["acc"] = acc_bc
            p["pga"] = float(np.max(np.abs(acc_bc))) if len(acc_bc) else 0.0
            cut_any = True
            n_files += 1

        if not cut_any:
            continue
        n_pairs += 1
        keep_pct = 100.0 * (i1 - i0) / max(ref_len, 1)
        print(f"  ✓ {stn:<12s} window {i0 * dt_ref:7.2f} → {i1 * dt_ref:7.2f} s"
              f"   ({keep_pct:4.1f}% of {ref_len} samples)")

        if plt is not None:
            try:
                if plot_seed_cut(plt, ctx, comps, low, high,
                                 margin_pre, margin_post):
                    n_figs += 1
            except Exception as exc:                      # pragma: no cover
                print(f"      ⚠ comparison plot failed for {stn}: {exc}")

    if n_files == 0:
        print("  ⚠ No component could be cut — seeds left unchanged.")
        return

    print(f"\n  ✅ Cut + baseline-corrected {n_files} components "
          f"({n_pairs} station pairs)")
    print("     NS/EW share the same window; scoring and the saved .acc use "
          "the corrected records")
    if plt is None:
        print("  ⚠ matplotlib not available — cut figures skipped")
    else:
        print(f"  → {n_figs} figure(s) in 'Figures{suffix}/SeedCut/'")


# ---------------------------------------------------------------------------
# C picker (Lomax FilterPicker5) — cut windows from phase picks, via ctypes
# ---------------------------------------------------------------------------
#
# The cut window of a seed can be defined by the Anthony Lomax FilterPicker5
# C picker instead of the Arias-intensity rule.  The picker is compiled once
# into a shared library (./build_picker_lib.sh) and called from Python with
# ctypes; the C sources are used unchanged.
#
#   ./build_picker_lib.sh                    # → src/libpicker.dylib | .so
#   python download_seeds.py --picker-cut    # scan every Seed/*/*.ASC record
#
# Library lookup order: --picker-lib, $PICKER_LIB, src/libpicker.{dylib,so}.


class PickData(ctypes.Structure):
    """Mirror of ``PickData`` in the picker's PickData.h."""

    _fields_ = [
        ("polarity", ctypes.c_int),             # POLARITY_POS/UNKNOWN/NEG
        ("polarityWeight", ctypes.c_double),
        ("indices", ctypes.c_double * 2),        # pick time -/+ uncertainty
        ("amplitude", ctypes.c_double),
        ("amplitudeUnits", ctypes.c_int),
        ("period", ctypes.c_double),
    ]


_PICKER_LIB = {"lib": None, "path": None}


def picker_lib_path(explicit=None):
    """Return the first existing picker shared library, or ``None``."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [explicit, os.environ.get("PICKER_LIB"),
                  os.path.join(here, "libpicker.dylib"),
                  os.path.join(here, "libpicker.so")]
    for path in candidates:
        if path and os.path.exists(path):
            return path
    return None


def load_picker_library(explicit=None):
    """Load ``libpicker`` with ctypes and declare ``Pick()``'s prototypes.

    Raises
    ------
    FileNotFoundError
        When no shared library is found (run ``./build_picker_lib.sh``).
    """
    if _PICKER_LIB["lib"] is not None:
        return _PICKER_LIB["lib"]

    path = picker_lib_path(explicit)
    if path is None:
        raise FileNotFoundError(
            "picker library not found — build it with './build_picker_lib.sh' "
            "or pass --picker-lib / set $PICKER_LIB")

    lib = ctypes.CDLL(path)
    pick_ptr = ctypes.POINTER(PickData)
    lib.Pick.argtypes = [
        ctypes.c_double,                          # deltaTime (dt)
        ctypes.POINTER(ctypes.c_float),           # sample[]
        ctypes.c_int,                             # num_samples
        ctypes.c_double, ctypes.c_double,         # filterWindow, longTermWindow
        ctypes.c_double, ctypes.c_double,         # threshold1, threshold2
        ctypes.c_double,                          # tUpEvent
        ctypes.POINTER(ctypes.c_void_p),          # FilterPicker5_Memory** (opaque)
        ctypes.c_int,                             # useMemory
        ctypes.POINTER(ctypes.POINTER(pick_ptr)),  # PickData***
        ctypes.POINTER(ctypes.c_int),             # *pnum_picks
        ctypes.c_char_p,                          # channel_id
    ]
    lib.Pick.restype = None
    lib.free_PickList.argtypes = [ctypes.POINTER(pick_ptr), ctypes.c_int]
    lib.free_PickList.restype = None
    lib.free_FilterPicker5_Memory.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
    lib.free_FilterPicker5_Memory.restype = None

    _PICKER_LIB["lib"] = lib
    _PICKER_LIB["path"] = path
    return lib


def run_c_picker(acc, dt, filter_window=None, long_term_window=None,
                 threshold1=10.0, threshold2=10.0, t_up_event=None,
                 channel_id="PY"):
    """Run FilterPicker5 on one component and return its picks.

    The parameters are those of ``Pick()`` (FilterPicker5.h).  When the
    windows are omitted, the same auto-scaling as ``picker_func_test.c`` is
    used (filter 300·dt, long-term 500·dt, tUpEvent 20·dt).

    Parameters
    ----------
    acc : array_like
        Component samples (any amplitude unit — the picker is scale-free).
    dt : float
        Sampling interval [s].

    Returns
    -------
    list of dict
        ``{time_s, index0, index1, polarity, amplitude, period}`` sorted by
        time; the pick itself lies midway between ``index0`` and ``index1``.
    """
    lib = load_picker_library()
    dt = float(dt)
    arr = np.ascontiguousarray(acc, dtype=np.float32)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        return []

    fw = float(filter_window) if filter_window else 300.0 * dt
    ltw = float(long_term_window) if long_term_window else 500.0 * dt
    tup = float(t_up_event) if t_up_event else 20.0 * dt

    mem = ctypes.c_void_p(None)
    pick_list = ctypes.POINTER(ctypes.POINTER(PickData))()
    num_picks = ctypes.c_int(0)
    try:
        lib.Pick(
            ctypes.c_double(dt),
            arr.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            ctypes.c_int(arr.size),
            ctypes.c_double(fw), ctypes.c_double(ltw),
            ctypes.c_double(float(threshold1)),
            ctypes.c_double(float(threshold2)),
            ctypes.c_double(tup),
            ctypes.byref(mem), ctypes.c_int(0),
            ctypes.byref(pick_list), ctypes.byref(num_picks),
            str(channel_id).encode("ascii", "replace"),
        )
        picks = []
        for idx in range(num_picks.value):
            p = pick_list[idx].contents
            picks.append({
                "time_s": dt * 0.5 * (p.indices[0] + p.indices[1]),
                "index0": float(p.indices[0]),
                "index1": float(p.indices[1]),
                "polarity": int(p.polarity),
                "amplitude": float(p.amplitude),
                "period": float(p.period),
            })
    finally:
        if num_picks.value:
            lib.free_PickList(pick_list, num_picks.value)
        lib.free_FilterPicker5_Memory(ctypes.byref(mem))

    picks.sort(key=lambda item: item["time_s"])
    return picks


def picker_cut_window(acc_g, dt, pre_s=5.0, post_s=5.0, min_duration_s=10.0,
                      fallback="arias", arias_low=0.1, arias_high=99.0,
                      picker_kwargs=None):
    """Sample range ``[i0, i1)`` of the cut window identified by the C picker.

    The window starts ``pre_s`` seconds before the earliest pick and ends
    ``post_s`` seconds after the latest one, is widened to at least
    ``min_duration_s``, and is clipped to the record.

    When the picker returns no pick, ``fallback`` decides what to do:
    ``"arias"`` (Arias window, ``arias_low``–``arias_high`` % with the same
    pre/post margins), ``"whole"`` (keep the full record) or ``"skip"``.

    Returns
    -------
    dict or None
        ``{i0, i1, picks, source}`` where ``source`` is ``"picker"``,
        ``"arias"`` or ``"whole"``; ``None`` when nothing usable was found.
    """
    acc = np.asarray(acc_g, dtype=float)
    n = acc.size
    if n < 4:
        return None
    dt = float(dt)

    picks = run_c_picker(acc, dt, **(picker_kwargs or {}))
    if picks:
        t0 = picks[0]["time_s"] - float(pre_s)
        t1 = picks[-1]["time_s"] + float(post_s)
        if t1 - t0 < float(min_duration_s):
            t1 = t0 + float(min_duration_s)
        i0 = max(0, int(round(t0 / dt)))
        i1 = min(n, int(round(t1 / dt)))
        if i1 - i0 >= 4:
            return {"i0": i0, "i1": i1, "picks": picks, "source": "picker"}

    if fallback == "skip":
        return None
    if fallback == "whole":
        return {"i0": 0, "i1": n, "picks": picks, "source": "whole"}

    i0, i1 = arias_window(acc, dt, arias_low, arias_high, pre_s, post_s)
    if i1 - i0 < 4:
        return None
    return {"i0": i0, "i1": i1, "picks": picks, "source": "arias"}


def parse_seed_asc(filepath):
    """Read one ESM per-component ASCII seed record (``*.ASC``).

    The file is an ESM DYNA 1.2 export: ``KEY: value`` header lines (some
    values wrap onto following lines) followed by the samples, one per line,
    in the unit declared by ``UNITS`` (``cm/s^2`` for acceleration records).

    Returns
    -------
    dict or None
        Header fields (upper-case keys), ``dt``, ``acc_g`` (in g), the
        grouping provenance (``event_id``, ``network``, ``station``,
        ``location``, ``stream``) and ``start_time``/``pga``.
    """
    with open(filepath, "r", errors="replace") as fh:
        lines = fh.read().splitlines()

    # --- data section: the trailing block of all-numeric lines -------------
    start = len(lines)
    for i in range(len(lines) - 1, -1, -1):
        tokens = lines[i].split()
        if not tokens:
            continue
        try:
            [float(tok) for tok in tokens]
        except ValueError:
            break
        start = i
    block = [ln for ln in lines[start:] if ln.strip()]
    if not block:
        return None
    try:
        values = np.array(block, dtype=float)       # fast path: one/line
    except ValueError:
        values = np.array([float(ln.split()[0]) for ln in block], dtype=float)

    # --- header: "KEY: value" (continuation lines merged into previous key) -
    header = {}
    last_key = None
    for ln in lines[:start]:
        if ":" in ln:
            key, _, val = ln.partition(":")
            key = key.strip().upper().replace(" ", "_")
            if key and len(key) < 60 and " " not in key:
                header[key] = val.strip()
                last_key = key
        elif last_key and ln.strip():
            header[last_key] = (header[last_key] + " " + ln.strip()).strip()

    def _get(*keys):
        for key in keys:
            val = header.get(key)
            if val not in (None, ""):
                return val
        return None

    try:
        dt = float(_get("SAMPLING_INTERVAL_S", "SAMPLING_INTERVAL", "DELTA"))
    except (TypeError, ValueError):
        dt = 0.005
    units = _get("UNITS") or ""
    acc_g = np.asarray(values, dtype=float) / units_to_g_factor(units)

    # channel: header STREAM, else token 4 of NET.STA.LOC.CHA.D.EVENT...ASC
    stream = (_get("STREAM") or "").upper()
    if not stream:
        for token in os.path.basename(filepath).split("."):
            if len(token) == 3 and token[0] in "HBL" and token[-1] in "NEZ12":
                stream = token.upper()
                break

    event_id = _get("EVENT_ID") or "UNKNOWN"
    event_name = header.get("EVENT_NAME") or ""
    if event_name.strip().lower() in ("", "none", "nan", "unknown"):
        event_name = event_id

    return {
        "path": filepath,
        "header": header,
        "event_id": event_id,
        "event_name": event_name,
        "network": _get("NETWORK") or "",
        "station": _get("STATION_CODE", "STATION") or "UNK",
        "location": (_get("LOCATION") or "").strip(),
        "stream": stream,
        "units": units,
        "dt": dt,
        "npts": int(acc_g.size),
        "acc_g": acc_g,
        "start_time": _get("DATE_TIME_FIRST_SAMPLE_YYYYMMDD_HHMMSS"),
        "pga": float(np.max(np.abs(acc_g))) if acc_g.size else 0.0,
    }


def _horizontal_axis(stream):
    """Map a channel code to ``NS``/``EW``/``UD`` (``None`` if unknown)."""
    code = (stream or "").upper().rstrip()
    if not code:
        return None
    return {"N": "NS", "1": "NS", "E": "EW", "2": "EW",
            "Z": "UD", "3": "UD"}.get(code[-1])


def _seed_datetime_plus(start_time, seconds):
    """``YYYYMMDD_HHMMSS[.fff]`` plus *seconds* → ``YYYY-MM-DD HH:MM:SS.mmm``."""
    if not start_time:
        return ""
    text = str(start_time).strip()
    base = None
    for fmt in ("%Y%m%d_%H%M%S.%f", "%Y%m%d_%H%M%S"):
        try:
            base = datetime.strptime(text, fmt)
            break
        except ValueError:
            continue
    if base is None:
        return ""
    return (base + timedelta(seconds=float(seconds))).strftime(
        "%Y-%m-%d %H:%M:%S.%f")[:-3]


PICKER_CUT_CSV_FIELDS = [
    "tier", "event_id", "event_name", "network", "station", "location",
    "ns_file", "ew_file", "ns_stream", "ew_stream",
    "dt_s", "i0", "i1", "window_start_s", "window_end_s", "window_source",
    "npts_orig", "npts_cut", "duration_s",
    "ns_picks", "ew_picks", "ns_first_pick_s", "ns_last_pick_s",
    "ew_first_pick_s", "ew_last_pick_s",
    "pga_ns_orig_g", "pga_ew_orig_g", "pga_ns_cut_g", "pga_ew_cut_g",
    "start_time_utc", "cut_start_utc", "cut_end_utc", "acc_file_ns", "acc_file_ew",
]


def write_picker_cut_csv(filepath, rows):
    """Write the identified cut windows as a CSV table."""
    with open(filepath, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=PICKER_CUT_CSV_FIELDS,
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return filepath


def plot_picker_cut(plt, comps, i0, i1, out_path):
    """Original vs picker-cut accelerogram (acc/vel/disp, NS and EW)."""
    fig, axes = plt.subplots(3, 2, figsize=(15, 10), sharex="col")
    rows = (("acc", r"Acceleration [cm/s$^2$]"),
            ("vel", "Velocity [cm/s]"),
            ("spo", "Displacement [cm]"))

    for col, axis_name in enumerate(("NS", "EW")):
        rec = comps.get(axis_name)
        if rec is None:
            for r in range(3):
                axes[r, col].set_visible(False)
            continue
        dt = float(rec["dt"])
        raw = rec["acc_g"]
        i1c = min(i1, raw.size)
        if i1c - i0 < 4:
            for r in range(3):
                axes[r, col].set_visible(False)
            continue
        t_o, acc_o, vel_o, disp_o = baseline_correct_seed(raw, dt)
        t_c, acc_c, vel_c, disp_c = baseline_correct_seed(raw[i0:i1c], dt)
        t_c = t_c + i0 * dt
        orig = {"acc": acc_o * G_CM_S2, "vel": vel_o, "spo": disp_o}
        cut = {"acc": acc_c * G_CM_S2, "vel": vel_c, "spo": disp_c}
        color = "tab:red" if axis_name == "NS" else "tab:blue"

        for r, (key, ylabel) in enumerate(rows):
            ax = axes[r, col]
            ax.plot(t_o, orig[key], color="0.6", lw=0.8, label="original")
            ax.plot(t_c, cut[key], color=color, lw=1.0,
                    label="cut + baseline")
            ax.axvline(i0 * dt, color="k", ls="--", lw=0.8)
            ax.axvline(i1c * dt, color="k", ls="--", lw=0.8)
            for pick in rec.get("picks", []):
                ax.axvline(pick["time_s"], color="tab:green", ls=":", lw=0.7)
            ax.grid(alpha=0.3)
            if r == 0:
                ax.set_title(f"{rec['stream'] or axis_name}  ({axis_name})")
                ax.legend(fontsize=9, loc="upper right")
            if col == 0:
                ax.set_ylabel(ylabel)
            if r == 2:
                ax.set_xlabel("Time [s]")

    ref = comps.get("NS") or comps.get("EW")
    fig.suptitle(f"Picker cut — {ref['event_name']} / {ref['station']}  "
                 f"(window {i0}–{i1} samples, green dotted = picks)",
                 fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out_path, dpi=120)
    plt.close(fig)
    return out_path


def picker_cut_seeds(args):
    """STEP 4c (standalone, ``--picker-cut``) — cut windows from C-picker picks.

    Reads every ``*.ASC`` record found under ``--seed-root`` (default
    ``Seed/``), runs the Lomax FilterPicker5 picker on each horizontal
    component, and derives one common NS/EW window per station record:

      * window start = earliest pick − ``--pick-pre`` seconds;
      * window end   = latest pick  + ``--pick-post`` seconds;
      * widened to ``--pick-min-duration`` and clipped to the record;
      * no pick found → ``--pick-fallback`` (arias / whole / skip).

    For each tier directory the function writes, under ``<tier>/PickerCut/``:

      * the cut + baseline-corrected accelerograms as PEER ``.acc`` files;
      * ``picker_cut_windows.csv`` with every window and its UTC bounds;
      * ``figures/pickercut_<station>_<event>.png`` (unless
        ``--no-picker-figures``).

    A combined CSV is written to ``<seed-root>/PickerCut/picker_cut_windows.csv``.
    """
    seed_root = getattr(args, "seed_root", None) or "Seed"
    if not os.path.isdir(seed_root):
        alt = os.path.join("..", seed_root)
        if os.path.isdir(alt):
            seed_root = alt
        else:
            print(f"  ❌ seed root not found: {seed_root}")
            sys.exit(1)

    pre = float(getattr(args, "pick_pre", 5.0))
    post = float(getattr(args, "pick_post", 5.0))
    min_dur = float(getattr(args, "pick_min_duration", 10.0))
    fallback = getattr(args, "pick_fallback", "arias")
    limit = int(getattr(args, "pick_limit", 0) or 0)
    make_figs = not getattr(args, "no_picker_figures", False)
    arias_low = float(getattr(args, "arias_low", 0.1))
    arias_high = float(getattr(args, "arias_high", 99.0))
    picker_kwargs = {
        "filter_window": getattr(args, "pick_filter_window", None),
        "long_term_window": getattr(args, "pick_long_term_window", None),
        "threshold1": getattr(args, "pick_threshold1", 10.0),
        "threshold2": getattr(args, "pick_threshold2", 10.0),
        "t_up_event": getattr(args, "pick_tupevt", None),
    }

    print("─" * 70)
    print("PICKER CUT ── Cut windows from FilterPicker5 phase picks (ctypes)")
    print("─" * 70)
    try:
        load_picker_library(getattr(args, "picker_lib", None))
    except Exception as exc:
        print(f"  ❌ {exc}")
        sys.exit(1)
    print(f"  Picker library: {_PICKER_LIB['path']}")
    print(f"  Window rule:    first pick −{pre:g} s → last pick +{post:g} s "
          f"(min {min_dur:g} s; fallback: {fallback})")
    print(f"  Seed root:      {seed_root}")

    plt = None
    if make_figs:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            print("  ⚠ matplotlib not available — cut figures skipped")
            plt = None

    # A tier is a folder holding *.ASC records: either a sub-folder of
    # --seed-root (normal case) or --seed-root itself (single-tier runs).
    root_entries = os.listdir(seed_root)
    tier_entries = []
    if any(f.upper().endswith(".ASC")
           and os.path.isfile(os.path.join(seed_root, f)) for f in root_entries):
        tier_entries.append((os.path.basename(os.path.abspath(seed_root)),
                             seed_root))
    tier_entries += [(d, os.path.join(seed_root, d)) for d in sorted(root_entries)
                     if os.path.isdir(os.path.join(seed_root, d))
                     and not d.startswith(".")]
    if not tier_entries:
        print(f"  ❌ no tier directories under {seed_root}")
        sys.exit(1)

    all_rows = []
    n_figs_total = 0
    for tier, tier_dir in tier_entries:
        asc_files = sorted(f for f in os.listdir(tier_dir)
                           if f.upper().endswith(".ASC"))
        if not asc_files:
            continue
        print(f"\n── {tier}: {len(asc_files)} ASC record(s)")

        groups = defaultdict(dict)
        n_bad = 0
        for fname in asc_files:
            try:
                rec = parse_seed_asc(os.path.join(tier_dir, fname))
            except Exception as exc:                   # pragma: no cover
                print(f"  ⚠ {fname}: {exc}")
                n_bad += 1
                continue
            if rec is None or rec["acc_g"].size < 4:
                n_bad += 1
                continue
            axis = _horizontal_axis(rec["stream"])
            if axis not in ("NS", "EW"):
                continue                                # vertical: not a pair
            key = (rec["event_id"], rec["network"], rec["station"],
                   rec["location"])
            groups[key].setdefault(axis, rec)

        pairs = [g for g in groups.values() if "NS" in g and "EW" in g]
        if limit:
            pairs = pairs[:limit]
        print(f"   {len(groups)} record group(s), {len(pairs)} NS/EW pair(s)"
              + (f", {n_bad} unreadable" if n_bad else ""))

        out_dir = os.path.join(tier_dir, "PickerCut")
        os.makedirs(out_dir, exist_ok=True)
        fig_dir = os.path.join(out_dir, "figures")
        if plt is not None:
            os.makedirs(fig_dir, exist_ok=True)

        rows = []
        n_done = n_skip = 0
        for comps in sorted(pairs, key=lambda g: (g["NS"]["station"],
                                                   g["NS"]["event_id"])):
            windows = {}
            for axis in ("NS", "EW"):
                rec = comps[axis]
                win = picker_cut_window(
                    rec["acc_g"], rec["dt"], pre, post, min_dur,
                    fallback=fallback, arias_low=arias_low,
                    arias_high=arias_high, picker_kwargs=picker_kwargs)
                windows[axis] = win
                rec["picks"] = win["picks"] if win else []
            if not all(windows.values()):
                n_skip += 1
                continue

            i0 = min(w["i0"] for w in windows.values())
            i1 = max(w["i1"] for w in windows.values())
            ns, ew = comps["NS"], comps["EW"]
            npts_orig = max(ns["acc_g"].size, ew["acc_g"].size)
            if min(i1, ns["acc_g"].size) - i0 < 4 or \
               min(i1, ew["acc_g"].size) - i0 < 4:
                n_skip += 1
                continue

            row = {
                "tier": tier, "event_id": ns["event_id"],
                "event_name": ns["event_name"], "network": ns["network"],
                "station": ns["station"], "location": ns["location"],
                "ns_file": os.path.basename(ns["path"]),
                "ew_file": os.path.basename(ew["path"]),
                "ns_stream": ns["stream"], "ew_stream": ew["stream"],
                "dt_s": f"{ns['dt']:.6f}", "i0": i0, "i1": i1,
                "window_start_s": f"{i0 * ns['dt']:.3f}",
                "window_end_s": f"{i1 * ns['dt']:.3f}",
                "window_source": "/".join(sorted({w["source"]
                                                   for w in windows.values()})),
                "npts_orig": npts_orig, "npts_cut": 0,
                "duration_s": "",
                "start_time_utc": _seed_datetime_plus(ns["start_time"], 0.0),
                "cut_start_utc": _seed_datetime_plus(ns["start_time"], i0 * ns["dt"]),
                "cut_end_utc": _seed_datetime_plus(ns["start_time"], i1 * ns["dt"]),
            }
            for axis, rec, tag in (("NS", ns, "ns"), ("EW", ew, "ew")):
                picks = rec["picks"]
                row[f"{tag}_picks"] = len(picks)
                row[f"{tag}_first_pick_s"] = (f"{picks[0]['time_s']:.3f}"
                                               if picks else "")
                row[f"{tag}_last_pick_s"] = (f"{picks[-1]['time_s']:.3f}"
                                              if picks else "")
                row[f"pga_{tag}_orig_g"] = f"{rec['pga']:.4f}"

            n_written = 0
            for axis, rec, tag in (("NS", ns, "ns"), ("EW", ew, "ew")):
                i1c = min(i1, rec["acc_g"].size)
                raw = np.asarray(rec["acc_g"], dtype=float)
                try:
                    _t, acc_bc, _v, _d = baseline_correct_seed(
                        raw[i0:i1c], float(rec["dt"]))
                except Exception as exc:               # pragma: no cover
                    print(f"  ⚠ {rec['station']}/{rec['stream']}: baseline "
                          f"correction failed ({exc}); raw cut kept")
                    acc_bc = raw[i0:i1c]
                out_name = os.path.splitext(os.path.basename(rec["path"]))[0] + ".acc"
                write_peer_acc(os.path.join(out_dir, out_name),
                               rec["event_name"], rec["station"],
                               rec["stream"], acc_bc, float(rec["dt"]))
                row[f"acc_file_{tag}"] = out_name
                row[f"pga_{tag}_cut_g"] = (
                    f"{float(np.max(np.abs(acc_bc))):.4f}" if acc_bc.size else "")
                n_written = max(n_written, int(acc_bc.size))
            row["npts_cut"] = n_written
            row["duration_s"] = f"{n_written * ns['dt']:.3f}"

            if plt is not None:
                fig_name = (f"pickercut_{_safe_name(ns['station'])}_"
                            f"{_safe_name(ns['event_id'])}.png")
                try:
                    plot_picker_cut(plt, comps, i0, i1,
                                    os.path.join(fig_dir, fig_name))
                    n_figs_total += 1
                except Exception as exc:               # pragma: no cover
                    print(f"  ⚠ figure failed for {ns['station']}: {exc}")

            rows.append(row)
            n_done += 1

        if rows:
            write_picker_cut_csv(os.path.join(out_dir, "picker_cut_windows.csv"),
                                 rows)
            all_rows.extend(rows)
        print(f"   ✓ {n_done} pair(s) cut, {n_skip} skipped"
              f" → {out_dir}/")

    combined_dir = os.path.join(seed_root, "PickerCut")
    if all_rows:
        os.makedirs(combined_dir, exist_ok=True)
        path = write_picker_cut_csv(
            os.path.join(combined_dir, "picker_cut_windows.csv"), all_rows)
        print("\n" + "─" * 70)
        print(f"  ✅ {len(all_rows)} station pair(s) cut, "
              f"{n_figs_total} figure(s)")
        print(f"  → combined table: {path}")
    else:
        print("\n  ⚠ No NS/EW pair could be processed.")


def select_pairs(ctx):
    """Cap the inventory to the station pairs closest to the target in M–R.

    Pairs are ranked with :func:`pair_proximity` and a deterministic
    ``(event, station)`` tie-break, so the outcome does not depend on the
    download/archive iteration order.  The per-event cap is honoured while
    it is active.  The result is stored on ``ctx.selected_stations``.
    """
    all_records = ctx.all_records
    all_peer = ctx.all_peer
    args = ctx.args
    mag, scenario_hyp = ctx.mag, ctx.hyp
    max_pairs = ctx.max_pairs
    max_per_event, max_chan_per_event = ctx.max_per_event, ctx.max_chan_per_event
    per_event_cap_active = ctx.per_event_cap_active
    applied_tiers = ctx.applied_tiers
    tmp = ctx.tmp

    # ==================================================================
    #  PAIR SELECTION — hard cap (30 pairs = 60 waveform files) applied to
    #  the pairs CLOSEST to the target in magnitude–distance space.
    #
    #  This second filter is only applied when the first filter (ESM
    #  flatfile query) returned ≥ min_seeds records (default 50 records
    #  = 25 station pairs).  If fewer records were found, the tiered
    #  refinement is skipped and the complete station pairs are capped
    #  by proximity as well.
    #
    #  The tier windows mirror the tiers that actually produced the records
    #  (including the conditional ±2.0 magnitude tier).  Because the applied
    #  tiers are nested, their union equals the widest applied window.
    #
    #  Within that window, pairs are ranked by the same composite proximity
    #  score used before download:
    #      proximity = |M_pair − M_target| + |R_hyp_pair − R_hyp_target| / 50
    #  The TARGET_PAIRS closest pairs are kept; a deterministic
    #  (event, station) tie-break makes the result independent of the
    #  download/archive iteration order.
    #
    #  PER-EVENT DIVERSITY CAP (same relaxation rule as Tier 4):
    #  at most max_per_event station pairs per event (= 2×max_per_event
    #  waveform files) are kept while the cap is active.  It is active only
    #  when Tiers 0–3 already met min_seeds and is dropped as soon as the
    #  magnitude window had to be widened.
    # ==================================================================

    # Build all possible station pairs from the raw inventory
    raw_groups = defaultdict(dict)
    for p in all_peer:
        raw_groups[(p["source_event"], p["station"])][p["channel"]] = p

    # Hard cap on the number of station pairs entering scoring.
    # max_pairs = max_seeds // 2 → default 60 // 2 = 30 pairs (60 files).
    TARGET_PAIRS = max_pairs

    if len(all_records) >= args.min_seeds:
        # ── Enough records: run the pair refinement ──
        pair_tiers = [
            {"label": f"Pair filter — {t['label']}",
             "mag_range": t["mag_range"], "hyp_tol": t["hyp_tol"]}
            for t in applied_tiers
        ]

        # Applied tiers are nested (mag_range / hyp_tol never shrink), so the
        # widest one defines the admissible candidate set.
        widest = max(pair_tiers, key=lambda t: (t["mag_range"], t["hyp_tol"]))
        m_min = mag - widest["mag_range"]
        m_max = mag + widest["mag_range"]
        d_min = max(0, scenario_hyp - widest["hyp_tol"])
        d_max = scenario_hyp + widest["hyp_tol"]

        candidates = []
        n_no_mw = 0
        for key, comps in raw_groups.items():
            if "HNN" not in comps or "HNE" not in comps:
                continue
            p_ns = comps["HNN"]
            p_mag = p_ns.get("magnitude")
            p_dist = p_ns.get("distance") or scenario_hyp
            if p_mag is None or p_mag <= 0:
                n_no_mw += 1          # no Mw → the pair is discarded
                continue
            if m_min <= p_mag <= m_max and d_min <= p_dist <= d_max:
                candidates.append((key, comps, p_mag, p_dist))

        # Keep the TARGET_PAIRS pairs CLOSEST to the target in magnitude–
        # distance space.  The (event, station) tie-break makes the result
        # deterministic and independent of download/archive order.
        candidates.sort(key=lambda c: (pair_proximity(c[1], mag, scenario_hyp), c[0]))
        if n_no_mw:
            print(f"  ⏭  {n_no_mw} pair(s) discarded (no Mw)")

        selected_stations = {}  # (event, stn) → comps
        per_event_counts = {}   # event id → pairs already kept
        print("\n── Pair selection from raw inventory ──")
        print(f"  Window (widest applied tier): M∈[{m_min:.2f},{m_max:.2f}]  "
              f"R∈[{d_min:.1f},{d_max:.1f}] km")
        if per_event_cap_active:
            print(f"  🔒 Per-event cap: ≤{max_per_event} pairs "
                  f"(≤{max_chan_per_event} files) per event")
        n_capped = 0
        for key, comps, p_mag, p_dist in candidates:
            if len(selected_stations) >= TARGET_PAIRS:
                break
            if per_event_cap_active:
                ev = key[0]
                if per_event_counts.get(ev, 0) >= max_per_event:
                    n_capped += 1
                    continue
                per_event_counts[ev] = per_event_counts.get(ev, 0) + 1
            selected_stations[key] = comps
            print(f"    ✓  {key[1]:<12s}  M={p_mag:.2f}  R={p_dist:.1f} km  "
                  f"(proximity={pair_proximity(comps, mag, scenario_hyp):.3f})")
        print(f"  Kept {len(selected_stations)}/{len(candidates)} pairs closest "
              f"to the target (cap = {TARGET_PAIRS} pairs = {TARGET_PAIRS*2} files)")
        if n_capped:
            print(f"  ⏭  {n_capped} pair(s) skipped by the per-event cap "
                  f"(≤{max_per_event} per event)")

        if len(selected_stations) < TARGET_PAIRS:
            n = len(selected_stations)
            print(f"\n  ⚠ Only {n} complete station pairs inside the window.")
            print(f"     Requested up to {TARGET_PAIRS} pairs for scoring.")
            if n == 0:
                print("  ❌ No station pairs — aborting.")
                shutil.rmtree(tmp, ignore_errors=True)
                sys.exit(1)
            print(f"     → Continuing with the {n} pairs that were found.")
    else:
        # ── Too few records: skip tiered pair refinement, cap complete pairs ──
        print(f"\n  ⚠ First filter found only {len(all_records)} records "
              f"(<{args.min_seeds}), skipping tiered pair refinement.")
        complete = [
            (key, comps) for key, comps in raw_groups.items()
            if "HNN" in comps and "HNE" in comps
        ]
        # Mw is mandatory: pairs whose Mw is unknown/zero are discarded.
        candidates = [
            (key, comps) for key, comps in complete
            if (comps["HNN"].get("magnitude") or 0) > 0
        ]
        n_no_mw = len(complete) - len(candidates)
        if n_no_mw:
            print(f"     ⏭  {n_no_mw} complete pair(s) discarded (no Mw)")
        # --strict-mw: the widest applied tier window also applies to the pairs
        # taken from the raw inventory (there is no other window check here).
        if ctx.strict_mw and applied_tiers:
            widest = max(applied_tiers, key=lambda t: (t["mag_range"], t["hyp_tol"]))
            m_lo = mag - widest["mag_range"]
            m_hi = mag + widest["mag_range"]
            in_window = [c for c in candidates
                         if m_lo <= c[1]["HNN"].get("magnitude", 0) <= m_hi]
            n_out = len(candidates) - len(in_window)
            if n_out:
                print(f"     ⏭  {n_out} complete pair(s) discarded "
                      f"(Mw outside [{m_lo:.2f}, {m_hi:.2f}])")
            candidates = in_window
        candidates.sort(key=lambda c: (pair_proximity(c[1], mag, scenario_hyp), c[0]))
        selected_stations = dict(cap_per_event(
            candidates,
            event_key=lambda c: c[0][0],
            cap=max_per_event if per_event_cap_active else None,
            total_limit=TARGET_PAIRS,
        ))
        n_pairs = len(selected_stations)
        if n_pairs == 0:
            print("  ❌ No complete station pairs (HNN+HNE) in inventory — aborting.")
            shutil.rmtree(tmp, ignore_errors=True)
            sys.exit(1)
        print(f"     → Using the {n_pairs} complete pair(s) closest to the "
              f"target (cap = {TARGET_PAIRS} pairs)")
        if per_event_cap_active:
            print(f"     🔒 Per-event cap: ≤{max_per_event} pairs "
                  f"(≤{max_chan_per_event} files) per event")

    # Build station_items from the filtered selection
    station_items = list(selected_stations.items())
    print(f"\n  → {len(station_items)} station pairs enter RotD50 scoring")

    ctx.selected_stations = selected_stations
    return selected_stations


def plot_magnitude_distance(ctx):
    """Diagnostic figure: raw inventory, refined selection and tier windows."""
    all_peer = ctx.all_peer
    selected_stations = ctx.selected_stations
    mag, depth, epi = ctx.mag, ctx.depth, ctx.epi
    vs30, faulting, scenario_hyp = ctx.vs30, ctx.faulting, ctx.hyp
    scenario_name, gmpe_code = ctx.scenario_name, ctx.gmpe_code
    seed_gmpe_dir = ctx.seed_gmpe_dir
    tier_results = ctx.tier_results

    # ==================================================================
    #  Magnitude–distance distribution figure
    # ==================================================================
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle

        fig, ax = plt.subplots(figsize=(9, 6))

        # ── Raw repository: all stations from all_peer (before tier filtering) ──
        raw_stations = {}
        for p in all_peer:
            key = (p["source_event"], p["station"])
            if key in raw_stations:
                continue
            mag_p = p.get("magnitude")
            if mag_p is None or mag_p <= 0:
                # No usable Mw: the point has no magnitude coordinate and is
                # not plotted at an invented (target) magnitude.
                continue
            raw_stations[key] = {
                "mag": mag_p,
                "dist": p.get("distance") or scenario_hyp,
            }
        raw_mags = [v["mag"] for v in raw_stations.values()]
        raw_dists = [v["dist"] for v in raw_stations.values()]
        ax.scatter(raw_mags, raw_dists, c="#e5e7eb", s=14, alpha=0.5,
                   label=f"Raw inventory ({len(raw_stations)} event–station pairs)", zorder=2)

        # ── Refined selection: stations that passed the tiered pair filter ──
        ref_mags, ref_dists = [], []
        if selected_stations:
            for key, comps in selected_stations.items():
                p_ns = comps.get("HNN") or next(iter(comps.values()))
                ref_mags.append(p_ns.get("magnitude"))
                ref_dists.append(p_ns.get("distance") or scenario_hyp)
            ax.scatter(ref_mags, ref_dists, c="#93c5fd", s=20, alpha=0.7,
                       label=f"Refined inventory ({len(selected_stations)} event–station pairs)", zorder=3)

        # Mark the target scenario
        ax.scatter([mag], [scenario_hyp], marker="*", c="#dc2626", s=200,
                   edgecolors="white", linewidths=0.8, label="Target scenario", zorder=5)

        # Draw tier rectangles
        tier_list = build_tiers(mag, depth, epi, vs30, faulting)
        # Include the conditional ±2.0 magnitude tier only if it was applied
        if any("conditional" in tr["label"] for tr in tier_results):
            tier_list.append(build_extreme_tier())
        tier_colors = ["#dbeafe", "#e0e7ff", "#f3e8ff", "#fef3c7", "#fee2e2", "#ffedd5"]
        for ti, tier in enumerate(tier_list):
            if ti >= len(tier_colors):
                break
            m_range = tier["mag_range"]
            h_tol = tier["hyp_tol"]
            rect = Rectangle(
                (mag - m_range, scenario_hyp - h_tol),
                2 * m_range, 2 * h_tol,
                facecolor=tier_colors[ti], edgecolor="#94a3b8", linewidth=0.8,
                alpha=0.35, zorder=1,
                label=f"Tier {ti}: ±{m_range} M, ±{h_tol} km"
            )
            ax.add_patch(rect)

        # Ensure axes cover all data
        all_x = raw_mags + ref_mags + [mag]
        all_y = raw_dists + ref_dists + [scenario_hyp]
        if all_x:
            x_pad = max(0.3, (max(all_x) - min(all_x)) * 0.15)
            y_pad = max(5.0, (max(all_y) - min(all_y)) * 0.15)
            ax.set_xlim(min(all_x) - x_pad, max(all_x) + x_pad)
            ax.set_ylim(min(all_y) - y_pad, max(all_y) + y_pad)

        ax.set_xlabel("Magnitude (Mw)", fontsize=13)
        ax.set_ylabel("Hypocentral distance (km)", fontsize=13)
        ax.set_title(f"Seed accelerograms — {scenario_name} / {gmpe_code}", fontsize=14)
        ax.legend(fontsize=9, loc="upper left", framealpha=0.85)
        ax.grid(True, alpha=0.3)
        fig.tight_layout()

        magdist_name = f"MagDist_{scenario_name}_{gmpe_code}.pdf"
        magdist_path = os.path.join(seed_gmpe_dir, magdist_name)
        fig.savefig(magdist_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  ✓ Magnitude–distance distribution: {magdist_name}")
    except Exception as e:
        print(f"  ⚠ Could not create magnitude–distance distribution figure: {e}")


def score_pairs(ctx):
    """STEP 5–6 — pair HNN/HNE, compute RotD50 and rank against the target.

    Ranking uses the amplitude-matched, frequency-weighted MSPE (shape only)
    evaluated on 20 log-spaced frequencies; the full-resolution spectrum is
    recomputed later, but only for the pairs that are actually saved.  The
    ranked list is stored on ``ctx.scored_pairs``.
    """
    args = ctx.args
    mag, vs30 = ctx.mag, ctx.vs30
    min_pairs, max_pairs = ctx.min_pairs, ctx.max_pairs
    target_freq, target_amp_g = ctx.target_freq, ctx.target_amp_g
    selected_stations = ctx.selected_stations
    tmp = ctx.tmp

    # ==================================================================
    #  STEP 5–6 — Pair HNN/HNE by station, compute RotD50, rank by MSPE
    #  CRITERIA:
    #  ───────────────────────────────────────────────────────────────
    #  5a. Pairing:  Each station must have BOTH HNN (NS-like) and HNE
    #      (EW-like) horizontal components. Stations missing either are
    #      skipped. dt and npts must match between components (±1e-6).
    #
    #  5b. RotD50:   Computed via signal_analysis.rotresp() using 1°
    #      rotation increments (0-179°), 50th percentile (Boore 2010).
    #      Damping = 5%, frequency range defined by target spectrum.
    #
    #  5c. Valid frequency mask: only frequencies where BOTH:
    #        - f ∈ [FREQ_MIN, FREQ_MAX] = [0.5, 33.0] Hz
    #        - target_amp_g > 0 (positive spectral acceleration)
    #      are included in the MSPE computation.
    #
    #  5d. Spectral match score — amplitude-matched Weighted Mean Squared
    #      Percentage Error (shape only).  The RotD50 spectrum is first
    #      normalised to the target mean level:
    #        α = mean(Target) / mean(RotD50)          [valid band]
    #        MSPE_amp = Σ w_i · ((α·RotD50_i − Target_i) / Target_i)² × 100%
    #        Weights:  3.0 for f ∈ [1.0, 10.0] Hz (engineering band)
    #                  1.0 for other frequencies
    #        Final Score = max(0, 100 − MSPE_amp)
    #      The saved .acc files are scaled by α before writing.
    #
    #  5e. Ranking:  station pairs sorted by ascending MSPE_amp
    #      (best match = lowest MSPE_amp = highest Score)
    # ==================================================================
    print("─" * 70)
    print("STEP 5–6 ── Pair components, compute RotD50, rank vs GMPE target (squared distance)")
    print("─" * 70)

    station_items = list(selected_stations.items())

    # Valid frequency band for MSPE comparison
    valid_mask = (target_freq >= FREQ_MIN) & (target_freq <= FREQ_MAX) & (target_amp_g > 0)

    # ── Score on 20 logarithmically‑spaced frequency points ──
    score_freq = np.logspace(np.log10(FREQ_MIN), np.log10(FREQ_MAX), 20)
    # Interpolate the target GMPE spectrum onto the log‑spaced grid
    score_target = interpolate_to_target(target_freq, target_amp_g, score_freq)
    score_valid = score_target > 0

    # ─────────────────────────────────────────────────────────────────
    #  Score all selected station pairs (using 20 log‑spaced frequencies).
    #
    # ─────────────────────────────────────────────────────────────────
    scored_pairs = []
    n_total = len(station_items)
    for pidx, ((ev_id, stn), comps) in enumerate(station_items):
        if "HNN" not in comps or "HNE" not in comps:
            continue

        p_ns = comps["HNN"]
        p_ew = comps["HNE"]

        # Mw is mandatory: a pair without it is never scored or saved.
        pair_mw = p_ns.get("magnitude")
        if pair_mw is None or pair_mw <= 0:
            continue

        if abs(p_ns["dt"] - p_ew["dt"]) > 1e-6 or len(p_ns["acc"]) != len(p_ew["acc"]):
            print(f"  ⚠ Skipping {stn}: dt/npts mismatch "
                  f"(NS dt={p_ns['dt']}/{len(p_ns['acc'])}, "
                  f"EW dt={p_ew['dt']}/{len(p_ew['acc'])})")
            continue

        try:
            # Compute RotD50 at the 20 log‑spaced frequency points
            rotd50_lo, _, _ = compute_rotd50(
                p_ns["acc"], p_ew["acc"], p_ns["dt"], score_freq, damping=5,
                full_output=False
            )
            # Interpolate to the exact target GMPE frequency grid
            rotd50_lo = interpolate_to_target(score_freq, rotd50_lo, score_freq)
        except Exception as e:
            print(f"  ⚠ RotD50 failed for {stn}: {e}")
            continue

        if np.sum(score_valid) == 0:
            continue

        # ── Amplitude‑matched MSPE (shape only) — weighted score ──
        mspe_amp, scale, scaled_sa = compute_amplitude_matched_mspe(
            rotd50_lo, score_target, score_freq, score_valid)

        scored_pairs.append({
            "event_name": p_ns["event_name"],
            "station": stn,
            "magnitude": pair_mw,
            "distance": p_ns.get("distance") or 0,
            "vs30_val": p_ns.get("vs30_val") or vs30,
            "pga_ns": round(p_ns["pga"], 2),
            "pga_ew": round(p_ew["pga"], 2),
            "rotd50_mape": mspe_amp,
            "rotd50_sa": rotd50_lo,
            "mspe_amp": mspe_amp,
            "scale": scale,
            "scaled_sa": scaled_sa,
            "acc_ns": p_ns["acc"],
            "acc_ew": p_ew["acc"],
            "dt": p_ns["dt"],
            "source_event": ev_id,
        })

        score_amp = max(0, 100.0 - mspe_amp)
        print(f"  [{pidx+1:>3}/{n_total}] {stn:<12s}  "
              f"MSPE_amp={mspe_amp:>8.4f}%  Score={score_amp:>6.1f}  "
              f"(α={scale:.4f})")

    # Final sort by amplitude‑matched MSPE (shape agreement)
    scored_pairs.sort(key=lambda x: x["mspe_amp"])

    if len(scored_pairs) < min_pairs:
        n_wave = len(scored_pairs) * 2
        if len(scored_pairs) == 0:
            print("\n  ❌ No complete station pairs after RotD50 scoring. Aborting.")
            shutil.rmtree(tmp, ignore_errors=True)
            sys.exit(1)
        print(f"\n  ⚠ Only {len(scored_pairs)} complete station pairs ({n_wave} waveforms).")
        print(f"     Requested minimum was {min_pairs} pairs ({args.min_seeds} waveforms).")
        print(f"     → Continuing with {len(scored_pairs)} pair(s) that passed scoring.")

    print(f"  Computed RotD50 for {len(scored_pairs)} station pairs "
          f"({len(scored_pairs)*2} waveform files)")
    print(f"  RotD50 MSPE_amp range: [{scored_pairs[0]['rotd50_mape']:.4f}% "
          f"– {scored_pairs[-1]['rotd50_mape']:.2f}%]")
    n_keep = min(max_pairs, len(scored_pairs))
    print(f"  → Keeping {n_keep} pairs = {n_keep*2} waveform files")

    ctx.score_freq = score_freq
    ctx.valid_mask = valid_mask
    ctx.scored_pairs = scored_pairs
    return scored_pairs


def save_outputs(ctx):
    """STEP 7 — recompute full-resolution spectra and write the seed files.

    The scoring stage worked on 20 log-spaced frequencies for speed; the
    pairs that are kept are rescored on the complete target grid, scaled by
    α and written to ``Input{SUFFIX}/`` plus the analysis metadata to
    ``Seed/{scenario}_{gmpe}/``.
    """
    max_pairs = ctx.max_pairs
    input_dir, seed_gmpe_dir = ctx.input_dir, ctx.seed_gmpe_dir
    seed_scenario_dir = ctx.seed_scenario_dir
    target_freq, target_amp_g = ctx.target_freq, ctx.target_amp_g
    valid_mask = ctx.valid_mask
    scored_pairs = ctx.scored_pairs

    # ==================================================================
    #  STEP 7 — Final selection: keep top-N best-matching pairs
    #  CRITERION:
    #  ───────────────────────────────────────────────────────────────
    #  The candidate pool entering scoring was already capped to the
    #  max_pairs station pairs CLOSEST to the target in magnitude–distance
    #  space (see PAIR SELECTION above).  Within that capped pool, pairs are
    #  ranked by ascending MSPE and the top N are kept:
    #      N = min(max_pairs, len(scored_pairs))
    #  with:
    #      max_pairs = max_seeds // 2   (default 60 waveform files → 30 pairs)
    #      min_pairs = ceil(min_seeds / 2) (default 50 waveform files → 25 pairs)
    #
    #  This ensures:
    #    - At least min_pairs are saved (if available)
    #    - At most max_pairs are saved (default 30 pairs = 60 files)
    #    - Only complete station pairs (HNN + HNE) are included
    #    - The kept SET is the max_pairs closest in M–R; its output ordering
    #      is by RotD50 spectral match to the GMPE target
    #
    #  Output files are named: file{NNN}_{STATION}_{CHANNEL}.acc
    #  and placed in Input{SUFFIX}/ (inputs for rspm09) alongside target.tgt.
    #  Analysis files (metadata, .tgt spectra, report, PDF) go to
    #  Seed/{scenario}_{gmpe}/.
    # ==================================================================
    print("─" * 70)
    print("STEP 7 ── Save best RotD50 pairs (Input/ + Seed/)")
    print("─" * 70)

    n_pairs_save = min(max_pairs, len(scored_pairs))
    best_pairs = scored_pairs[:n_pairs_save]

    # Recompute RotD50 at full frequency resolution for the saved pairs
    # (scoring used 20 log‑spaced points for speed; output needs full 100 pt)
    for pair in best_pairs:
        try:
            rotd50_full, _, _ = compute_rotd50(
                pair["acc_ns"], pair["acc_ew"], pair["dt"],
                target_freq, damping=5, full_output=False)
            # Interpolate to the exact target GMPE frequency grid
            rotd50_full = interpolate_to_target(target_freq, rotd50_full, target_freq)
            pair["rotd50_sa"] = rotd50_full
            # Recompute amplitude-matched MSPE at full resolution for the metadata
            mspe_amp_full, scale_full, scaled_full = compute_amplitude_matched_mspe(
                rotd50_full, target_amp_g, target_freq, valid_mask)
            pair["rotd50_mape"] = mspe_amp_full
            pair["mspe_amp"] = mspe_amp_full
            pair["scale"] = scale_full
            pair["scaled_sa"] = scaled_full
        except Exception as e:
            print(f"  ⚠ Full-resolution RotD50 failed for {pair['station']}: {e}")

    metadata_rows = []
    file_counter = 0
    for pair_idx, pair in enumerate(best_pairs):
        pair_num = pair_idx + 1
        score = round(max(0, 100.0 - pair["rotd50_mape"]), 1)

        # --- NS component (→ Input{SUFFIX}/ for rspm09), scaled by α ---
        file_counter += 1
        ns_name = f"file{file_counter:03d}_{pair['station']}_HNN.acc"
        scale = pair.get("scale", 1.0)
        write_peer_acc(
            os.path.join(input_dir, ns_name),
            pair["event_name"], pair["station"], "HNN",
            pair["acc_ns"] * scale, pair["dt"]
        )

        # --- EW component (→ Input{SUFFIX}/ for rspm09), scaled by α ---
        file_counter += 1
        ew_name = f"file{file_counter:03d}_{pair['station']}_HNE.acc"
        write_peer_acc(
            os.path.join(input_dir, ew_name),
            pair["event_name"], pair["station"], "HNE",
            pair["acc_ew"] * scale, pair["dt"]
        )

        # Store filenames in pair dict for later use in PDF/plots
        pair["file_ns"] = ns_name
        pair["file_ew"] = ew_name
        pair["pair_number"] = f"P{pair_num:03d}"

        metadata_rows.append({
            "pair_number": f"P{pair_num:03d}",
            "file_ns": ns_name,
            "file_ew": ew_name,
            "event_name": pair["event_name"],
            "station": pair["station"],
            "magnitude": pair["magnitude"],
            "distance_km": round(pair["distance"], 1),
            "vs30": round(pair["vs30_val"]),
            "score": score,
            "rotd50_mape_pct": round(pair["rotd50_mape"], 2),
            "score_amp": round(max(0, 100.0 - pair.get("mspe_amp", 0)), 1),
            "mspe_amp_pct": round(pair.get("mspe_amp", 0), 2),
            "scale": round(pair.get("scale", 1.0), 4),
            "pga_ns_g": pair["pga_ns"],
            "pga_ew_g": pair["pga_ew"],
        })

    # Metadata + comparison → Seed/{scenario}_{gmpe}/ (analysis outputs)
    meta_path = os.path.join(seed_gmpe_dir, "seeds_metadata.csv")
    write_metadata_csv(meta_path, metadata_rows)
    synthesis_path = os.path.join(seed_gmpe_dir, "seeds_comparison.txt")
    print_summary(metadata_rows, filepath=synthesis_path)

    # Remove waveforms left over from a previous selection.  A stale
    # fileNNN_<other station>.acc sharing the same number with a file of the
    # current selection makes the seed ambiguous: Matching_handle.py,
    # IM_Analysis_SpectralMatched.py and Visualize.py could then use different
    # records for the same F-number (the matched signal looked time-shifted).
    keep = set()
    for row in metadata_rows:
        keep.update((row["file_ns"], row["file_ew"]))
    removed = 0
    if os.path.isdir(input_dir):
        for fname in os.listdir(input_dir):
            if (fname.startswith("file") and fname.endswith(".acc")
                    and fname not in keep):
                try:
                    os.remove(os.path.join(input_dir, fname))
                    removed += 1
                except OSError as exc:
                    print(f"  ⚠ cannot remove stale '{fname}': {exc}")
    if removed:
        print(f"  🧹 removed {removed} stale seed waveform(s) from "
              f"'{input_dir}/' (not part of the current selection)")

    n_wave = len(best_pairs) * 2
    print(f"\n  ✅ {len(best_pairs)} station pairs ({n_wave} waveform files)")
    print(f"     Waveform files (.acc) → {input_dir}/  (inputs for rspm09)")
    print(f"     Analysis files       → {seed_gmpe_dir}/")
    print(f"     Original waveforms   → {seed_scenario_dir}/")

    ctx.best_pairs = best_pairs
    ctx.metadata_rows = metadata_rows
    return best_pairs, metadata_rows


def save_rot50_spectra(ctx):
    """Write one ``.tgt`` RotD50 spectrum per saved station pair."""
    target_freq = ctx.target_freq
    seed_gmpe_dir = ctx.seed_gmpe_dir
    best_pairs = ctx.best_pairs

    # ==================================================================
    #  Save RotD50 spectra in .tgt format for each selected station
    #  (same directory as .acc files)
    # ==================================================================
    n_tgt = 0
    print("── Saving RotD50 spectra in .tgt format ──")
    for pair in best_pairs:
        stn = pair["station"]
        tgt_name = f"rot50_{stn}.tgt"
        tgt_path = os.path.join(seed_gmpe_dir, tgt_name)
        write_tgt_spectrum(tgt_path, stn, target_freq, pair["rotd50_sa"], damping=5)
        print(f"  ✓ {tgt_name}  (MSPE_amp={pair['rotd50_mape']:.2f}%)")
        n_tgt += 1
    print(f"  → {n_tgt} RotD50 .tgt files saved to '{seed_gmpe_dir}/'")


def write_selection_report(ctx):
    """Write the human-readable selection report (criteria, attempts, results)."""
    args = ctx.args
    mag, depth, epi = ctx.mag, ctx.depth, ctx.epi
    vs30, faulting, rake, scenario_hyp = ctx.vs30, ctx.faulting, ctx.rake, ctx.hyp
    suffix, target_fname = ctx.suffix, ctx.target_fname
    seed_gmpe_dir = ctx.seed_gmpe_dir
    tier_results = ctx.tier_results
    all_records = ctx.all_records
    metadata_rows = ctx.metadata_rows
    max_per_event, max_chan_per_event = ctx.max_per_event, ctx.max_chan_per_event
    per_event_cap_active = ctx.per_event_cap_active
    max_applied_mag_range = ctx.max_applied_mag_range

    # ==================================================================
    #  Generate comprehensive report in SEED/seed{suffix}/
    # ==================================================================
    report_path = os.path.join(seed_gmpe_dir, f"seed_selection_report{suffix}.txt")
    with open(report_path, "w") as f:
        f.write("=" * 80 + "\n")
        f.write("  SEED ACCELEROGRAM SELECTION REPORT\n")
        f.write(f"  Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"  Config:    {os.path.basename(args.config)}\n")
        f.write("=" * 80 + "\n\n")

        # --- Scenario ---
        f.write("─── Scenario ───\n")
        f.write(f"  Magnitude:         {mag}\n")
        f.write(f"  Depth:             {depth} km\n")
        f.write(f"  Epicentral dist:   {epi} km\n")
        f.write(f"  Hypocentral dist:  {scenario_hyp:.1f} km\n")
        f.write(f"  Vs30:              {vs30} m/s\n")
        f.write(f"  Rake:              {rake}\n")
        if faulting:
            f.write(f"  Faulting style:    {faulting} "
                    f"(imposed via --style-of-faulting)\n")
        else:
            f.write(f"  Faulting style:    NOT applied (default; enable with "
                    f"--style-of-faulting)\n")
        f.write(f"  Target file:       {target_fname}\n\n")

        # --- Search criteria & all attempts ---
        f.write("─── Search criteria & broadening attempts ───\n\n")
        f.write(f"{'Attempt':<45} {'Raw':>6} {'Filtered':>8} {'Status':<20}\n")
        f.write("-" * 80 + "\n")
        for tr in tier_results:
            f.write(f"{tr['label']:<45} {tr['n_raw']:>6} {tr['n_filtered']:>8} {tr['status']:<20}\n")
            if tr.get("n_no_mw"):
                f.write(f"  {'':48}records without Mw discarded: {tr['n_no_mw']}\n")
            if tr.get("n_out_mw"):
                lo, hi = tr.get("mag_window", (0, 0))
                f.write(f"  {'':48}records with Mw outside [{lo:.2f}, {hi:.2f}] "
                        f"discarded: {tr['n_out_mw']}\n")
            # Print the actual params used
            for pk, pv in tr['params'].items():
                if pk != 'output-format' and pk != 'include-fields':
                    f.write(f"  {'':48}{pk}: {pv}\n")
            f.write("\n")

        # --- Accepted records summary ---
        n_events = len(set(r.get("esm_event_id", "") for r in all_records))
        n_stations = len(set(r.get("station_code", "") for r in all_records))
        f.write("─── Accepted records ───\n")
        f.write(f"  Total channel records:    {len(all_records)}\n")
        f.write(f"  Unique events:            {n_events}\n")
        f.write(f"  Unique stations:          {n_stations}\n\n")

        # --- Per-event diversity cap ---
        f.write("─── Per-event diversity cap ───\n")
        f.write(f"  Max records per event:    {max_per_event} "
                f"({max_chan_per_event} waveform files)\n")
        f.write(f"  Active:                   "
                f"{'YES' if per_event_cap_active else 'NO (relaxed with the magnitude tier)'}\n")
        if not per_event_cap_active:
            f.write(f"  Reason:                   magnitude window widened to "
                    f"±{max_applied_mag_range:.1f} (Tiers 0–3 gave "
                    f"< {args.min_seeds} records)\n")
        f.write("\n")

        # --- Selected pairs table with filenames ---
        f.write("─── Selected station pairs (sorted by score, best first) ───\n\n")
        hdr = (f"{'Pair':>5}  {'Event':>22}  {'Station':>10}  {'Mag':>5}  "
               f"{'R_hyp':>6}  {'Vs30':>5}  {'Score':>6}  {'MSPE%':>7}  "
               f"{'+Score':>6}  {'+MSPE%':>7}  "
               f"{'α':>7}  {'PGA_NS[g]':>9}  {'PGA_EW[g]':>9}  {'Filename'}")
        f.write(hdr + "\n")
        f.write("-" * len(hdr) + "\n")
        for s in metadata_rows:
            f.write(
                f"{s['pair_number']:>5}  {s['event_name'][:22]:>22}  {s['station'][:10]:>10}  "
                f"{s['magnitude']:>5.1f}  {s['distance_km']:>6.0f}  "
                f"{s['vs30']:>5.0f}  {s['score']:>6.1f}  {s['rotd50_mape_pct']:>7.2f}  "
                f"{s['score_amp']:>6.1f}  {s['mspe_amp_pct']:>7.2f}  "
                f"{s['scale']:>7.4f}  "
                f"{s['pga_ns_g']:>9.4f}  {s['pga_ew_g']:>9.4f}  "
                f"{s['file_ns']}\n")
        f.write(f"\n  Total: {len(metadata_rows)} station pairs ({len(metadata_rows)*2} waveform files)\n")
        f.write("  Score = 100 − MSPE_amp  |  α = mean(Target)/mean(RotD50)\n")
        f.write("  Ranked by Score (amplitude-weighted, shape only) — file001 = best shape match\n")

    print(f"  ✓ Report: {report_path}")


def write_spectra_pdf(ctx):
    """Per-pair spectra PDF — one page per selected station pair."""
    target_freq, target_amp_g = ctx.target_freq, ctx.target_amp_g
    seed_gmpe_dir, suffix = ctx.seed_gmpe_dir, ctx.suffix
    best_pairs = ctx.best_pairs

    # ==================================================================
    #  Per-pair spectra PDF in SEED/seed{suffix}/
    # ==================================================================
    print("─" * 70)
    print("── Generating per-pair spectra PDFs")
    print("─" * 70)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        pdf_path = os.path.join(seed_gmpe_dir, f"seed_spectra{suffix}.pdf")
        from matplotlib.backends.backend_pdf import PdfPages
        with PdfPages(pdf_path) as pdf:
            for pair in best_pairs:
                fig, ax = plt.subplots(figsize=(8, 5))
                # Rasterized lines → avoids expensive vector paths in PDF
                ax.loglog(target_freq, target_amp_g, "k-", lw=2.5,
                          label="GMPE Target (RotD50)", rasterized=True)
                ax.loglog(target_freq, pair["rotd50_sa"], "--", lw=1.8,
                          color="crimson", rasterized=True,
                          label=f"RotD50  (MSPE_amp={pair['rotd50_mape']:.2f}%)")
                # Amplitude-matched spectrum (shape only)
                ax.loglog(target_freq, pair["scaled_sa"], "-.", lw=1.5,
                          color="seagreen", rasterized=True,
                          label=f"α·RotD50 (α={pair['scale']:.3f})  "
                                f"MSPE$_{{amp}}$={pair['mspe_amp']:.2f}%")

                ax.set_xlabel("Frequency [Hz]")
                ax.set_ylabel("SA [g]")
                score_val = max(0, 100.0 - pair.get("mspe_amp", 0))
                ax.set_title(f"{pair['station']}  —  M{pair['magnitude']:.1f}  "
                             f"R$_h$$_y$$_p$={pair['distance']:.0f} km  "
                             f"Vs30={pair['vs30_val']:.0f} m/s  "
                             f"Score={score_val:.1f}")
                ax.grid(True, which="both", alpha=0.3)
                ax.legend(fontsize=8, loc="lower left")
                # Annotation box with seed name, filename + weighted score
                ax.text(0.02, 0.02,
                        f"{pair.get('pair_number','')}  {pair['station']}  "
                        f"Score={score_val:.1f}",
                        transform=ax.transAxes, fontsize=9, va="bottom",
                        bbox=dict(boxstyle="round,pad=0.3", facecolor="wheat", alpha=0.8))
                fig.tight_layout()
                pdf.savefig(fig, dpi=150)
                plt.close(fig)
        print(f"  ✓ Per-pair spectra: {pdf_path}  ({len(best_pairs)} pages)")
    except ImportError:
        print("  ⚠ matplotlib not available — skipping per-pair PDFs")
    except Exception as e:
        print(f"  ⚠ Per-pair PDF error: {e}")


def plot_comparison(ctx):
    """Optional ``--plot``: target spectrum vs the best five RotD50 seeds."""
    args = ctx.args
    target_freq, target_amp_g = ctx.target_freq, ctx.target_amp_g
    score_freq = ctx.score_freq
    best_pairs = ctx.best_pairs
    suffix = ctx.suffix

    # ==================================================================
    #  Optional:  --plot (RotD50 comparison)
    # ==================================================================
    print("─" * 70)
    print("── Generating comparison plot (RotD50)")
    print("─" * 70)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(12, 7))
        ax.loglog(target_freq, target_amp_g, "k-", lw=3, label="GMPE Target (RotD50)")
        # Circle markers at the 20 log‑spaced scoring frequencies
        ax.loglog(score_freq,
                  interpolate_to_target(target_freq, target_amp_g, score_freq),
                  "ko", ms=4, label=f"Scoring pts ({len(score_freq)})")

        top5 = best_pairs[:5]
        colors = plt.cm.Set1(np.linspace(0, 1, len(top5) + 2))
        for j, pair in enumerate(top5):
            score_val = max(0, 100.0 - pair["rotd50_mape"])
            lbl = (f"{pair['station']}  Score={score_val:.1f}  "
                   f"(MSPE_amp={pair['rotd50_mape']:.2f}%)")
            ax.loglog(target_freq, pair["rotd50_sa"], "--", lw=1.5,
                      color=colors[j], label=lbl, rasterized=True)
            # Amplitude-matched spectrum (dotted, lighter shade)
            score_amp = max(0, 100.0 - pair.get("mspe_amp", 0))
            ax.loglog(target_freq, pair["scaled_sa"], ":", lw=1.2,
                      color=colors[j], alpha=0.8, rasterized=True,
                      label=f"{pair['station']} α·RotD50  "
                            f"Score$_{{amp}}$={score_amp:.1f}")

        ax.set_xlabel("Frequency [Hz]")
        ax.set_ylabel("SA [g]")
        ax.set_title(f"RotD50 spectra vs GMPE target  —  {os.path.basename(args.config)}")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8, loc="lower left")

        fig_dir = f"Figures{suffix}"
        os.makedirs(fig_dir, exist_ok=True)
        plot_path = os.path.join(fig_dir, f"seed_rotd50_comparison{suffix}.png")
        fig.savefig(plot_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  ✓ Plot: {plot_path}")
    except ImportError:
        print("  ⚠ matplotlib not available — skipping plot")
    except Exception as e:
        print(f"  ⚠ Plot error: {e}")


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

def main():
    """Run the whole seed-selection pipeline.

    Each stage is a self-contained function that reads and writes only the
    :class:`RunContext`, so this orchestrator stays a flat, readable list of
    steps (see the "Code layout" section of the module docstring).
    """
    args = parse_args()

    # `--picker-cut` is a standalone mode: it reads the seed files already on
    # disk and needs neither the config nor any network access.
    if getattr(args, "picker_cut", False):
        picker_cut_seeds(args)
        return

    if not args.config:
        print("  ❌ a config JSON path is required (except with --picker-cut)")
        sys.exit(2)

    ctx = build_run_context(args)

    # `--local` re-scores the seeds already on disk and never touches the network.
    if args.local:
        if getattr(args, "cut_seed", False):
            print("  ⚠ --cut-seed acts on freshly downloaded/acquired records; "
                  "it is ignored with --local")
        run_local_mode(ctx)
        return

    search_esm(ctx)
    selected, event_stations = select_records(ctx)

    if args.dry_run:
        print_dry_run(selected, event_stations)
        return

    acquire_waveforms(ctx, selected, event_stations)
    if args.cut_seed:
        cut_seeds(ctx)
    select_pairs(ctx)
    plot_magnitude_distance(ctx)
    score_pairs(ctx)
    save_outputs(ctx)
    save_rot50_spectra(ctx)
    write_selection_report(ctx)
    write_spectra_pdf(ctx)

    if args.plot:
        plot_comparison(ctx)

    # Cleanup
    shutil.rmtree(ctx.tmp, ignore_errors=False)
    print("\n" + "=" * 70)
    print("ALL DONE")
    print("=" * 70)


if __name__ == "__main__":
    main()
