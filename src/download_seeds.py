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
   - Rake angle (°)           → from SCENARIO (mapped to faulting style)

2. ESM FLATFILE QUERY CRITERIA (web service)
   -----------------------------------------
   Primary filters (API call):
     - Magnitude window:        M_target ± mag_range  [tiered: ±0.5 → ±1.5]
     - Epicentral distance:     Epi_target ± (hyp_tol + depth)  [loose pre-filter]
     - Event depth:             depth_target + depth_offset  [asymmetric: -5/+10 km]
     - Vs30 window:             Vs30_target ± vs30_range  [tiered: ±200 → ±500 → None]
     - Style of faulting:       mapped from rake  (SS / NF / TF / SS,NF,TF)
     - Quality class:           "BEST,GOOD"  (excludes poor-quality records)
     - Processing type:         "MP"  (manually processed waveforms only)

   Secondary filter (client-side, after API response):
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

5. WAVEFORM DOWNLOAD CRITERIA
   ---------------------------
   - Source:    ESM event-data service (DYNA ASCII format, ZIP)
   - Channels:  horizontal components only (HNN = NS, HNE = EW)
   - Vertical:  SKIPPED (HNZ / UD / Z components are discarded)
   - Format:    Converted from DYNA → PEER .acc format (units: g)
   - Archive:   Original DYNA files saved to Seed/{scenario_name}/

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
   WEIGHTED MEAN SQUARED PERCENTAGE ERROR (MSPE):

       MSPE = weighted_average( ((SA_rotd50 − SA_target) / SA_target)² ) × 100%

   Weights depend on frequency band:
     - [1.0, 10.0] Hz band:  weight = 3.0  (engineering-importance band)
     - Outside this band:     weight = 1.0

   Final SCORE = max(0, 100 − MSPE)   (100 = perfect match)

8. CANDIDATE CAP + TOP-N SELECTION (final output)
   ----------------------------------------------
   - Candidate pool capped to max_pairs station pairs CLOSEST to the
     target in magnitude–distance space:
         proximity = |M_pair − M_target| + |R_hyp_pair − R_hyp_target| / 50
     with a deterministic (event, station) tie-break.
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
  6. Compute RotD50 response spectrum for each station pair
  7. Compare RotD50 with GMPE target spectrum → weighted MSPE ranking
  8. Select the top station pairs, save to Seed/{scenario}_{gmpe}/

Usage:
  python download_seeds.py <config.json>                 # normal run
  python download_seeds.py <config.json> --dry-run        # preview only
  python download_seeds.py <config.json> --plot           # with comparison figure
  python download_seeds.py <config.json> --min-seeds 30   # custom minimum

Requires: numpy, scipy, requests
Optional: matplotlib (for --plot)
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
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict
from datetime import datetime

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


def weighted_mspe(rotd50_sa, target_amp_g, frequencies, valid_mask):
    """
    Compute weighted Mean Squared Percentage Error over the valid frequency range.

    Parameters
    ----------
    rotd50_sa, target_amp_g : ndarray  — full-length arrays
    frequencies             : ndarray  — corresponding frequencies (Hz)
    valid_mask              : ndarray bool — mask of frequencies to include

    Returns
    -------
    mspe : float  — weighted MSPE in percent
    """
    rel_err = ((rotd50_sa[valid_mask] - target_amp_g[valid_mask])
               / target_amp_g[valid_mask]) ** 2
    w = frequency_weights(frequencies[valid_mask])
    return float(np.average(rel_err, weights=w) * 100.0)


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

def map_rake_to_faulting(rake):
    """Map rake angle (°) to ESM style-of-faulting code(s)."""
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
                        # First valid non-zero magnitude in header order wins.
                        # Once a magnitude is set, skip subsequent fields (e.g.
                        # MAGNITUDE_L after MAGNITUDE_W) and reject 0 values.
                        if metadata["magnitude"] is None:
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


def convert_esm_zip_to_peer(zip_bytes, output_dir, station_prefix="", event_name="",
                             progress_callback=None):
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

                # Convert to g if not already in g (PEER .acc format expects g)
                units = parsed.get("units", "").lower().replace("^", "²").replace("gal", "cm/s²")
                if "m/s²" in units or "m/s2" in units:
                    factor = 9.80665  # 1 g in m/s²
                elif "cm/s²" in units or "cm/s2" in units:
                    factor =  980.665       # 1 g = 980 cm/s²
                else:
                    factor = 1.0      # already in g — no conversion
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
    "pga_ns_cm_s2", "pga_ew_cm_s2",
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
           f"{'α':>7}  {'θ°':>5}  "
           f"{'PGA_NS':>8}  {'PGA_EW':>8}")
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
            f"{s['pga_ns_cm_s2']:>8.2f}  {s['pga_ew_cm_s2']:>8.2f}")
    lines.append(sep)
    lines.append(f"Total: {len(seeds_info)} station pairs ({len(seeds_info)*2} waveform files)")
    lines.append(f"Score = 100 − MSPE_amp  |  α = mean(Target)/mean(RotD50)")
    lines.append(f"Ranked by Score (amplitude-weighted, shape only) — file001 = best shape match")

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
        Target scenario parameters from config.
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
    5. STYLE OF FAULTING      → style-of-faulting (mapped from rake)
    6. QUALITY CLASS          → quality-class = "BEST,GOOD"
    7. PROCESSING TYPE        → processing-type = "MP" (manually processed)
    8. OUTPUT FORMAT          → output-format = "csv"

    The hypocentral-distance filter is applied in Python after the
    query (epicentral distance is used as a loose pre-filter in the
    API call, then hyp_dist is checked client-side).
    """
    # Loose epicentral pre-filter: enough to cover the hyp tolerance
    epi_extra = tier["hyp_tol"] + (depth or 0)
    p = {
        "min-magnitude": str(max(mag - tier["mag_range"], 0)),
        "max-magnitude": str(mag + tier["mag_range"]),
        "min-epicentral-distance": str(max(epi - epi_extra, 0)),
        "max-epicentral-distance": str(epi + epi_extra),
        "style-of-faulting": faulting,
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
    return "  " + ", ".join(parts) if parts else "  (no distance/depth filters)"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Download seed accelerograms from ESM and select best matches to GMPE target.\n"
                     "--min-seeds and --max-seeds refer to number of .acc waveform files (not station pairs)."
    )
    parser.add_argument("config", help="Path to config JSON file")
    parser.add_argument("--dry-run", action="store_true",
                        help="Only query — preview what would be downloaded")
    parser.add_argument("--local", action="store_true",
                        help="Skip download: read existing seed .acc files from Input{SUFFIX}/ "
                             "instead of querying ESM. Files must follow "
                             "fileNUM_STATION_COMPONENT.acc naming.")
    parser.add_argument("--plot", action="store_true",
                        help="Generate SA comparison figure")
    parser.add_argument("--token-file", type=str, default=DEFAULT_TOKEN_PATH,
                        help=f"Path to ESM token file (default: ~/.esmtoken)")
    parser.add_argument("--min-seeds", type=int, default=MIN_SEEDS,
                        help=f"Minimum number of .acc waveform files (default {MIN_SEEDS}, "
                             f"i.e. {MIN_SEEDS//2} station pairs)")
    parser.add_argument("--max-seeds", type=int, default=MAX_SEEDS,
                        help=f"Maximum number of .acc waveform files (default {MAX_SEEDS}, "
                             f"i.e. {MAX_SEEDS//2} station pairs)")
    args = parser.parse_args()

    # Resolve token: use default path only if the file actually exists
    token_path = args.token_file
    if not os.path.exists(token_path):
        token_path = None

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
    # e.g. _HF_SMS_Ab2014 → scenario="HF_SMS", gmpe_code="Ab2014"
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
    faulting = map_rake_to_faulting(rake)
    # Hypocentral distance of the scenario
    scenario_hyp = math.sqrt(epi**2 + depth**2)

    print(f"  Scenario:  M{mag}  depth={depth} km  Epi={epi} km  "
          f"R_hyp={scenario_hyp:.1f} km  Vs30={vs30}  rake={rake} → {faulting}")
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

    # ==================================================================
    #  LOCAL MODE — read existing .acc files from Input directory
    # ==================================================================
    if args.local:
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
                print(f"\n  ❌ No complete station pairs found. Aborting.")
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
                "pga_ns_cm_s2": pair["pga_ns"], "pga_ew_cm_s2": pair["pga_ew"],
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
        return

    # ==================================================================
    #  STEP 2–3 — Query ESM flatfile with broadening
    # ==================================================================
    print("─" * 70)
    print("STEP 2–3 ── Query ESM flatfile (broadening if needed)")
    print("─" * 70)

    def safe_float(v, default=0):
        """Safely parse a string to float, returning *default* on failure."""
        try:
            return float(v) if v else default
        except (ValueError, TypeError):
            return default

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
        filtered = []
        for r in records:
            rhyp = safe_float(r.get("hyp_dist"), default=None)
            if rhyp is not None and abs(rhyp - scenario_hyp) <= hyp_tol:
                # Tag each record with the tier it came from (for tiered scoring)
                r["_tier"] = tier_idx
                r["_tier_label"] = tier["label"]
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

        print(f"  → {len(filtered)} channel records within R_hyp={scenario_hyp:.0f}±{hyp_tol} km"
              f"  ({n_new} new, accumulated {len(all_records)})")

        tier_results.append({"label": tier["label"], "params": params,
                            "n_raw": len(records), "n_filtered": len(filtered),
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

    if len(all_records) < args.min_seeds:
        n = len(all_records)
        n_wave = n // 2 * 2
        if n == 0:
            print(f"\n  ❌ No records found after all broadening — nothing to download.")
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
                "raw_records", "filtered_records", "status"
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
                    "filtered_records": tr["n_filtered"],
                    "status": tr["status"],
                }
                w.writerow(row)
        print(f"  ✓ Tier search history: {tier_csv}")
    except Exception as e:
        print(f"  ⚠ Could not write tier CSV: {e}")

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
    #  are selected for download.
    # ==================================================================
    print("\n── Sorting and selecting records ──")

    for r in all_records:
        r["_mag"] = safe_float(r.get("mw"))
        r["_hyp"] = safe_float(r.get("hyp_dist"), default=scenario_hyp + 999)
        # prefer preferred_vs30_m_s, fallback vs30_m_s
        vs30_val = r.get("preferred_vs30_m_s") or r.get("vs30_m_s")
        r["_vs30"] = safe_float(vs30_val)
        r["_pga"] = safe_float(r.get("rotd50_pga"))
        r["_mag_diff"] = abs(r["_mag"] - mag)
        r["_hyp_diff"] = abs(r["_hyp"] - scenario_hyp)

    # Sort by tier (tightest first), then by composite proximity score
    all_records.sort(key=lambda r: (r.get("_tier", 99), r["_mag_diff"] + r["_hyp_diff"] / 50.0))

    selected = all_records[:args.max_seeds * 2]
    print(f"  Selected {len(selected)} channel records "
          f"→ up to {len(selected)//2*2} waveform files")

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

    # ==================================================================
    #  DRY RUN
    # ==================================================================
    if args.dry_run:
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
        return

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
            print(f"     → Reading locally (applying tier filters)...")
            n_skipped = 0
            for fpath in local_files:
                with open(fpath, "rb") as fh:
                    raw = fh.read()
                parsed = parse_dyna_ascii(raw)
                if parsed is None:
                    continue
                # Convert to g if needed
                units = parsed.get("units", "").lower().replace("^", "²").replace("gal", "cm/s²")
                if "m/s²" in units or "m/s2" in units:
                    factor = 9.80665
                elif "cm/s²" in units or "cm/s2" in units:
                    factor = 980.665
                else:
                    factor = 1.0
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
                    r["magnitude"] = safe_float(_rm.get("mw"), mag)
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

    # ---- 4b. Download remaining stations individually (by waveform) ----
    # Build a flat list of (event_id, station, event_name) to download one by one
    dl_jobs = []
    for eid, info in sorted(event_stations.items()):
        for stn in sorted(info["stations"]):
            if (eid, stn) not in covered_stations:
                dl_jobs.append((eid, stn, info["event_name"]))
    n_jobs = len(dl_jobs)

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
                    r["magnitude"] = safe_float(rec.get("mw"))
                    r["distance"] = safe_float(rec.get("hyp_dist"), 999)
                    vs30_v = rec.get("preferred_vs30_m_s") or rec.get("vs30_m_s")
                    r["vs30_val"] = safe_float(vs30_v)
                else:
                    r["magnitude"] = mag
                    r["distance"] = 999
                    r["vs30_val"] = vs30

        # Ensure event_name is populated (fall back to source_event)
        for r in results:
            if not r.get("event_name", "").strip():
                r["event_name"] = eid
        all_peer.extend(results)
        print(f"      ✓ {len(results)} component files")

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
    # ==================================================================

    # Build all possible station pairs from the raw inventory
    raw_groups = defaultdict(dict)
    for p in all_peer:
        raw_groups[(p["source_event"], p["station"])][p["channel"]] = p

    # Hard cap on the number of station pairs entering scoring.
    # max_pairs = max_seeds // 2 → default 60 // 2 = 30 pairs (60 files).
    TARGET_PAIRS = max_pairs

    def _pair_proximity(comps):
        """Composite M–R proximity of a pair to the target scenario.

        Lower = closer to the target:
            |M_pair − M_target| + |R_hyp_pair − R_hyp_target| / 50
        """
        p_ns = comps.get("HNN") or next(iter(comps.values()))
        p_mag = p_ns.get("magnitude") or mag
        p_dist = p_ns.get("distance") or scenario_hyp
        return abs(p_mag - mag) + abs(p_dist - scenario_hyp) / 50.0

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
        for key, comps in raw_groups.items():
            if "HNN" not in comps or "HNE" not in comps:
                continue
            p_ns = comps["HNN"]
            p_mag = p_ns.get("magnitude") or mag
            p_dist = p_ns.get("distance") or scenario_hyp
            if m_min <= p_mag <= m_max and d_min <= p_dist <= d_max:
                candidates.append((key, comps, p_mag, p_dist))

        # Keep the TARGET_PAIRS pairs CLOSEST to the target in magnitude–
        # distance space.  The (event, station) tie-break makes the result
        # deterministic and independent of download/archive order.
        candidates.sort(key=lambda c: (_pair_proximity(c[1]), c[0]))

        selected_stations = {}  # (event, stn) → comps
        print("\n── Pair selection from raw inventory ──")
        print(f"  Window (widest applied tier): M∈[{m_min:.2f},{m_max:.2f}]  "
              f"R∈[{d_min:.1f},{d_max:.1f}] km")
        for key, comps, p_mag, p_dist in candidates:
            if len(selected_stations) >= TARGET_PAIRS:
                break
            selected_stations[key] = comps
            print(f"    ✓  {key[1]:<12s}  M={p_mag:.2f}  R={p_dist:.1f} km  "
                  f"(proximity={_pair_proximity(comps):.3f})")
        print(f"  Kept {len(selected_stations)}/{len(candidates)} pairs closest "
              f"to the target (cap = {TARGET_PAIRS} pairs = {TARGET_PAIRS*2} files)")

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
        candidates = [
            (key, comps) for key, comps in raw_groups.items()
            if "HNN" in comps and "HNE" in comps
        ]
        candidates.sort(key=lambda c: (_pair_proximity(c[1]), c[0]))
        selected_stations = dict(candidates[:TARGET_PAIRS])
        n_pairs = len(selected_stations)
        if n_pairs == 0:
            print("  ❌ No complete station pairs (HNN+HNE) in inventory — aborting.")
            shutil.rmtree(tmp, ignore_errors=True)
            sys.exit(1)
        print(f"     → Using the {n_pairs} complete pair(s) closest to the "
              f"target (cap = {TARGET_PAIRS} pairs).")

    # Build station_items from the filtered selection
    station_items = list(selected_stations.items())
    print(f"\n  → {len(station_items)} station pairs enter RotD50 scoring")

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
            if key not in raw_stations:
                raw_stations[key] = {
                    "mag": p.get("magnitude") or mag,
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
                ref_mags.append(p_ns.get("magnitude") or mag)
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
    #  5d. Spectral match score — Weighted Mean Squared Percentage Error:
    #        MSPE = Σ w_i · ((RotD50_i − Target_i) / Target_i)²  × 100%
    #        Weights:  3.0 for f ∈ [1.0, 10.0] Hz (engineering band)
    #                  1.0 for other frequencies
    #        Final Score = max(0, 100 − MSPE)
    #
    #  5e. Ranking:  station pairs sorted by ascending MSPE
    #      (best match = lowest MSPE = highest Score)
    # ==================================================================
    print("─" * 70)
    print("STEP 5–6 ── Pair components, compute RotD50, rank vs GMPE target (squared distance)")
    print("─" * 70)

    # Group downloaded components by (event, station) to form HNN/HNE pairs
    station_groups = defaultdict(dict)
    for p in all_peer:
        key = (p["source_event"], p["station"])
        station_groups[key][p["channel"]] = p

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
            "magnitude": p_ns.get("magnitude") or mag,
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
            print(f"\n  ❌ No complete station pairs after RotD50 scoring. Aborting.")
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
"pga_ns_cm_s2": pair["pga_ns"],
            "pga_ew_cm_s2": pair["pga_ew"],
        })

    # Metadata + comparison → Seed/{scenario}_{gmpe}/ (analysis outputs)
    meta_path = os.path.join(seed_gmpe_dir, "seeds_metadata.csv")
    write_metadata_csv(meta_path, metadata_rows)
    synthesis_path = os.path.join(seed_gmpe_dir, "seeds_comparison.txt")
    print_summary(metadata_rows, filepath=synthesis_path)
    n_wave = len(best_pairs) * 2
    print(f"\n  ✅ {len(best_pairs)} station pairs ({n_wave} waveform files)")
    print(f"     Waveform files (.acc) → {input_dir}/  (inputs for rspm09)")
    print(f"     Analysis files       → {seed_gmpe_dir}/")
    print(f"     Original waveforms   → {seed_scenario_dir}/")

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
        f.write(f"  Faulting:          {faulting}\n")
        f.write(f"  Rake:              {rake}\n")
        f.write(f"  Target file:       {target_fname}\n\n")

        # --- Search criteria & all attempts ---
        f.write("─── Search criteria & broadening attempts ───\n\n")
        f.write(f"{'Attempt':<45} {'Raw':>6} {'Filtered':>8} {'Status':<20}\n")
        f.write("-" * 80 + "\n")
        for tr in tier_results:
            f.write(f"{tr['label']:<45} {tr['n_raw']:>6} {tr['n_filtered']:>8} {tr['status']:<20}\n")
            # Print the actual params used
            for pk, pv in tr['params'].items():
                if pk != 'style-of-faulting' and pk != 'output-format' and pk != 'include-fields':
                    f.write(f"  {'':48}{pk}: {pv}\n")
            f.write("\n")

        # --- Accepted records summary ---
        n_events = len(set(r.get("esm_event_id", "") for r in all_records))
        n_stations = len(set(r.get("station_code", "") for r in all_records))
        f.write("─── Accepted records ───\n")
        f.write(f"  Total channel records:    {len(all_records)}\n")
        f.write(f"  Unique events:            {n_events}\n")
        f.write(f"  Unique stations:          {n_stations}\n\n")

        # --- Selected pairs table with filenames ---
        f.write("─── Selected station pairs (sorted by score, best first) ───\n\n")
        hdr = (f"{'Pair':>5}  {'Event':>22}  {'Station':>10}  {'Mag':>5}  "
               f"{'R_hyp':>6}  {'Vs30':>5}  {'Score':>6}  {'MSPE%':>7}  "
               f"{'+Score':>6}  {'+MSPE%':>7}  "
               f"{'α':>7}  {'θ°':>5}  "
               f"{'PGA_NS':>8}  {'PGA_EW':>8}  {'Filename'}")
        f.write(hdr + "\n")
        f.write("-" * len(hdr) + "\n")
        for s in metadata_rows:
            f.write(
                f"{s['pair_number']:>5}  {s['event_name'][:22]:>22}  {s['station'][:10]:>10}  "
                f"{s['magnitude']:>5.1f}  {s['distance_km']:>6.0f}  "
                f"{s['vs30']:>5.0f}  {s['score']:>6.1f}  {s['rotd50_mape_pct']:>7.2f}  "
                f"{s['score_amp']:>6.1f}  {s['mspe_amp_pct']:>7.2f}  "
                f"{s['scale']:>7.4f}  "
                f"{s['pga_ns_cm_s2']:>8.2f}  {s['pga_ew_cm_s2']:>8.2f}  "
                f"{s['file_ns']}\n")
        f.write(f"\n  Total: {len(metadata_rows)} station pairs ({len(metadata_rows)*2} waveform files)\n")
        f.write(f"  Score = 100 − MSPE_amp  |  α = mean(Target)/mean(RotD50)\n")
        f.write(f"  Ranked by Score (amplitude-weighted, shape only) — file001 = best shape match\n")

    print(f"  ✓ Report: {report_path}")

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

    # ==================================================================
    #  Optional:  --plot (RotD50 comparison)
    # ==================================================================
    if args.plot:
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

    # Cleanup
    shutil.rmtree(tmp, ignore_errors=False)
    print("\n" + "=" * 70)
    print("ALL DONE")
    print("=" * 70)


if __name__ == "__main__":
    main()
