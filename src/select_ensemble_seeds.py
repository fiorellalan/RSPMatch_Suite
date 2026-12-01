#!/usr/bin/env python3
"""
select_ensemble_seeds.py — target-compatible SELECTION OF A SET of accelerograms.
=============================================================================

New, standalone tool. It does NOT modify or replace ``download_seeds.py``: it
only imports it (read-only) so that the database query, the record parsing and
the RotD50 combination are *identical* to the ones already validated in the
pipeline.

Input
-----
The SAME configuration JSON used by ``download_seeds.py``:

    {
      "SUFFIX": "_Ab2014",
      "TARGET_FILE": "target_Ab2014.tgt",
      "SCENARIO": {
        "Vs30": 800,
        "rake": 90,
        "events": { "ev1": { "magBT": 6.5, "depthRP3": 10, "Epi": 25 } }
      }
    }

The target spectrum is read from ``Input{SUFFIX}/{TARGET_FILE}`` — the very same
file produced by ``compute_targetspectra.py`` and used by ``download_seeds.py``.

What it does
------------
1. Scenario + target spectrum from the config JSON (same as ``download_seeds``).
2. Candidate search in the ESM database with the SAME tiered criteria
   (magnitude / depth / epicentral distance / Vs30 / style of faulting /
   quality class / processing type, then the client-side hypocentral filter).
3. Waveforms: re-uses the archive ``Seed/{scenario}/`` when the record is
   already there, otherwise downloads it from ESM (HNN + HNE only).
4. Response spectra: the two horizontal components are combined into **RotD50**
   with ``download_seeds.compute_rotd50`` (pyrotd, 1° rotations, 0–179°,
   5 % damping, 0.5–33 Hz) — exactly as in the existing pipeline.
5. Selection: chooses the set of N spectra whose individually SCALED mean best
   matches the target

       min  SUM_k w_k [ ( mean_i [ F_i * RotD50_i(T_k) ] ) / Target(T_k) - 1 ]^2
       s.t. N spectra (user-defined),  s_i in [min_scale, max_scale]

   The per-record factor F_i follows the SAME convention as
   ``download_seeds.py``:

       alpha_i = mean(Target) / mean(RotD50_i)      (amplitude matching)
       F_i     = alpha_i                            (default: --scale-mode alpha)

   i.e. every record is brought to the target level exactly as in the existing
   pipeline (alpha, computed with
   ``download_seeds.compute_amplitude_matched_mspe``).  Because alpha already
   fixes the level, an additional bounded factor is not needed; the factor is
   therefore only *traced* (per record, in the CSV/report) and its RANGE is
   written on the figure, so over-scaled records are immediately visible.
   ``--scale-mode`` can still add a user-bounded factor on top:

       alpha (default)          : F = alpha          (download_seeds exactly)
       alpha+ensemble           : F = alpha * s      (s in [min_scale, max_scale])
       ensemble                 : F = s              (no alpha normalisation)
6. Outputs (in ``Ensemble{SUFFIX}/``, nothing is overwritten elsewhere):
     acc/ens{NNN}_{STATION}_{HNN,HNE}.acc   waveform files, scaled by s_i
     rot50/rot50_{STATION}.tgt              per-record RotD50 (unscaled)
     seeds_ensemble.csv                     one row per selected spectrum
     ensemble_report.txt                    scales, mean/target, sigma_ln
     ensemble_mean.png                      target vs scaled spectra + mean
     mean_target.csv                        mean and ratio at every frequency

Target spectrum and units
=========================

* accelerograms in the ESM/DYNA archive declare their unit in the header
  (``UNITS: cm/s^2``); the unit is read from there and, if it is not g, the
  samples are converted to **g** right after parsing, *before* the RotD50 is
  computed, so that spectra, target and the ensemble mean are all compared in
  the same unit (g);
* the target spectrum (``TARGET_FILE``) is in **g**;
* the ``.acc`` files and the ``rot50_*.tgt`` spectra written in the output
  folder are in **g**, i.e. the same convention as ``download_seeds.py``.

Code check (ASCE 7-16 / EC8 style)
----------------------------------
Besides the least-squares fit, the run enforces (by default) the classical
rule that the AVERAGE spectrum stays inside a band around the target at every
frequency in the scoring range:

    (1 - band) <= mean_i[ s_i RotD50_i ] / Target <= (1 + band)

with ``--mean-band`` (default 0.10, i.e. ±10 %).  The bounds are hard: the
solver penalises exactly the violated frequencies (active-set quadratic
penalty) until the band is met.  If the pool/scale range cannot produce it,
the run says so explicitly (``⚠ NOT satisfied`` + the residual violation)
instead of silently returning a non-compliant set.  Disable with
``--mean-band none``, or set the sides individually with ``--mean-lower``
and ``--mean-upper``.

Scale factor bounds
-------------------
The default upper bound is **4.0** (``MAX_SCALE_DEFAULT``). The user can change
it with ``--max-scale``, but only through an explicit guarded path:

  * any value different from 4.0 prints a "CONDITION" banner (the change is
    acknowledged and recorded in the report);
  * a value above ``MAX_SCALE_HARD`` (6.0) is refused unless ``--force-scale``
    is also given, because beyond that the record no longer represents its
    original ground motion.

Usage
-----
    python select_ensemble_seeds.py <config.json> --n-spectra 12
    python select_ensemble_seeds.py <config.json> --n-spectra 7 --max-scale 2.0
    python select_ensemble_seeds.py <config.json> --n-spectra 10 --mean-band 0.05
    python select_ensemble_seeds.py <config.json> --n-spectra 10 --mean-band none
    python select_ensemble_seeds.py <config.json> --n-spectra 10 --no-download
    python select_ensemble_seeds.py <config.json> --n-spectra 10 --dry-run

Requires: numpy, requests, pyrotd (through download_seeds / signal_analysis).
Optional: matplotlib (figures).
"""

import argparse
import csv
import json
import math
import os
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from datetime import datetime

import numpy as np

import download_seeds as ds          # read-only reuse — never modified here
import ensemble_selection as es

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
MAX_SCALE_DEFAULT = 4.0   # default upper bound of the scale factor
MAX_SCALE_HARD = 6.0      # beyond this an explicit --force-scale is required
MIN_SCALE_DEFAULT = 1.0   # amplification only by default
N_SPECTRA_DEFAULT = 30    # spectra (= station pairs); >=30 recommended
POOL_DEFAULT = 0          # 0 = auto: max(2 * N, POOL_MIN) candidate pairs
POOL_MIN = 40             # smallest automatic candidate pool
N_SPECTRA_ASCE_HINT = 30  # below this the ASCE/EC8 band is rarely reachable
N_SCORE_FREQ = 20         # log-spaced scoring points over [FREQ_MIN, FREQ_MAX]
MEAN_TOL_DEFAULT = 0.10   # ±10 % band used in the "mean vs target" checks
MEAN_BAND_DEFAULT = 0.10  # ±10 % HARD band (ASCE 7-16 / EC8 style) or None


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _f(v, default=None):
    """Best-effort float conversion."""
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _units_to_g_factor(units):
    """Divisor converting the declared ``UNITS`` value to g (1.0 if it is g).

    The DYNA header states the unit (``UNITS: cm/s^2``), so no guessing is
    needed: read it, and if it is not g, convert.  The comparison uses the
    whole normalised string, which avoids the substring trap between cm/s² and
    m/s².
    """
    u = (units or "").strip().lower().replace("^", "").replace("²", "2").replace(" ", "")
    if u in ("", "g"):
        return 1.0
    if u in ("gal", "cm/s2", "cm/s/s"):
        return 980.665
    if u in ("m/s2", "m/s/s"):
        return 9.80665
    print(f"  ⚠ unrecognised UNITS {units!r} — acceleration assumed to be in g")
    return 1.0


def parse_mean_bounds(args):
    """Resolve the ASCE/EC8-style band into explicit (lower, upper) ratios.

    Priority: ``--mean-lower`` / ``--mean-upper`` (one side may stay open) over
    ``--mean-band``.  ``--mean-band none`` disables the check entirely.
    """
    band = args.mean_band
    if isinstance(band, str) and band.strip().lower() in ("none", "off", "no", ""):
        band = None
    band = None if band is None else float(band)

    lo = args.mean_lower
    hi = args.mean_upper
    if band is not None:
        if lo is None:
            lo = 1.0 - band
        if hi is None:
            hi = 1.0 + band
    if lo is not None and hi is not None and lo > hi:
        raise SystemExit(f"❌ mean band inconsistent: lower {lo:g} > upper {hi:g}")
    return lo, hi


def check_scale_bounds(min_scale, max_scale, force=False):
    """Validate the scale-factor range and enforce the 'changed max' condition.

    Returns the (min_scale, max_scale) actually used.
    """
    if min_scale > 0 and max_scale > 0 and min_scale > max_scale:
        raise SystemExit(f"❌ --min-scale ({min_scale}) > --max-scale ({max_scale})")
    if min_scale <= 0:
        raise SystemExit("❌ --min-scale must be > 0")
    if max_scale > MAX_SCALE_HARD and not force:
        print("─" * 70)
        print(f"❌ --max-scale={max_scale} exceeds the hard limit "
              f"({MAX_SCALE_HARD}).")
        print(f"   Scaling a record by more than {MAX_SCALE_HARD:g} distorts it "
              f"beyond physical meaning.")
        print("   If you really want this, re-run adding --force-scale.")
        print("─" * 70)
        raise SystemExit(1)
    if abs(max_scale - MAX_SCALE_DEFAULT) > 1e-12:
        print("─" * 70)
        print(f"⚠  SCALE CONDITION MET: max scale changed from the default "
              f"{MAX_SCALE_DEFAULT:g} to {max_scale:g}.")
        print(f"   The selection will be optimised on s ∈ [{min_scale:g}, "
              f"{max_scale:g}]; the value is recorded in the report.")
        print("─" * 70)
    return min_scale, max_scale


# ---------------------------------------------------------------------------
# STEP 1 — config JSON (same file as download_seeds.py)
# ---------------------------------------------------------------------------

def load_scenario(config_path):
    """Parse the download_seeds-style config and derive the scenario values."""
    with open(config_path) as fh:
        cfg = json.load(fh)

    suffix = cfg.get("SUFFIX", "")
    parts = suffix.lstrip("_").split("_")
    if len(parts) > 1:
        scenario_name = "_".join(parts[:-1])
        gmpe_code = parts[-1]
    else:
        scenario_name = suffix.lstrip("_")
        gmpe_code = scenario_name

    input_dir = f"Input{suffix}"
    target_fname = cfg.get("TARGET_FILE", f"target{suffix}.tgt")
    target_path = os.path.join(input_dir, target_fname)

    scen = cfg.get("SCENARIO", {})
    events = list(scen.get("events", {}).values())
    if not events:
        raise SystemExit("❌ No events in config SCENARIO")
    ev = events[0]

    mag = float(ev.get("magBT") or ev.get("mag", 0))
    depth = float(ev.get("depthRP3") or ev.get("depth", 0))
    epi = float(ev.get("Epi", 0))
    vs30 = float(scen.get("Vs30", 800))
    rake = scen.get("rake")

    return {
        "config": os.path.basename(config_path),
        "suffix": suffix,
        "scenario_name": scenario_name,
        "gmpe_code": gmpe_code,
        "input_dir": input_dir,
        "target_fname": target_fname,
        "target_path": target_path,
        "mag": mag,
        "depth": depth,
        "epi": epi,
        "vs30": vs30,
        "rake": rake,
        "faulting": ds.map_rake_to_faulting(rake),
        "scenario_hyp": math.sqrt(epi ** 2 + depth ** 2),
        "archive_dir": os.path.join("Seed", scenario_name),
    }


# ---------------------------------------------------------------------------
# STEP 2-3 — ESM candidate search (same tiers as download_seeds.py)
# ---------------------------------------------------------------------------

def tiered_search(p, max_records, verbose=True):
    """Query the ESM flatfile with the same broadening tiers as download_seeds.

    Stops as soon as ``max_records`` channel records have been accumulated.
    Records are tagged with ``_tier`` (narrowest tier wins, as they are
    accumulated in narrowing→broadening order).
    """
    records = []
    seen = set()
    log = []

    def run(tier, tier_idx):
        params = ds.params_from_tier(tier, p["mag"], p["depth"], p["epi"],
                                     p["vs30"], p["faulting"])
        if verbose:
            print(f"\n  {tier['label']}")
            print(ds.format_params_short(params))
        rows = ds.query_esm_flatfile(params)
        if rows is None:
            log.append({"label": tier["label"], "n": 0, "status": "query failed"})
            return 0
        n_new = 0
        for r in rows:
            rhyp = _f(r.get("hyp_dist"))
            if rhyp is None or abs(rhyp - p["scenario_hyp"]) > tier["hyp_tol"]:
                continue
            rid = (r.get("esm_event_id", ""), r.get("station_code", ""))
            if rid in seen:
                continue
            seen.add(rid)
            r["_tier"] = tier_idx
            r["_tier_label"] = tier["label"]
            records.append(r)
            n_new += 1
        if verbose:
            print(f"  → {n_new} new channel record(s)  "
                  f"(accumulated {len(records)})")
        log.append({"label": tier["label"], "n": n_new, "status": "ok"})
        return n_new

    tiers = ds.build_tiers(p["mag"], p["depth"], p["epi"], p["vs30"], p["faulting"])
    for idx, tier in enumerate(tiers):
        run(tier, idx)
        if len(records) >= max_records:
            break

    # Conditional extreme tier (only when the search is still very poor):
    # kept identical to download_seeds.py (trigger below 10 waveforms).
    if (len(records) // 2 * 2) < ds.LOW_COUNT_WAVEFORM_THRESHOLD:
        if verbose:
            print(f"\n  ⚠ fewer than {ds.LOW_COUNT_WAVEFORM_THRESHOLD} waveforms: "
                  f"applying the conditional ±{ds.EXTREME_MAG_RANGE} magnitude tier")
        run(ds.build_extreme_tier(), len(tiers))

    return records, log


def rank_records(records, p, max_records):
    """Keep the ``max_records`` channel records closest to the target scenario."""
    for r in records:
        m = _f(r.get("mw"), 0.0) or 0.0
        h = _f(r.get("hyp_dist"), p["scenario_hyp"] + 999.0)
        r["_mag"] = m
        r["_hyp"] = h
        r["_prox"] = abs(m - p["mag"]) + abs(h - p["scenario_hyp"]) / 50.0
    records.sort(key=lambda r: (r.get("_tier", 99), r["_prox"]))
    return records[:max_records]


# ---------------------------------------------------------------------------
# STEP 4 — obtain the waveforms (archive first, ESM download for the rest)
# ---------------------------------------------------------------------------

def read_archive(p, allowed, eid_to_name, verbose=True):
    """Read DYNA/ACC files already stored in ``Seed/{scenario}/``.

    Returns a list of component dicts (HNN / HNE) with keys used downstream:
    source_event, event_name, station, channel, acc, dt, pga, magnitude,
    distance, vs30_val.
    """
    comps = []
    adir = p["archive_dir"]
    if not os.path.isdir(adir):
        return comps
    files = sorted(
        f for f in os.listdir(adir)
        if os.path.splitext(f)[1].lower() in (".asc", ".txt", ".dat", ".acc")
    )
    if not files:
        return comps

    if verbose:
        print(f"\n  📂 archive '{adir}/': {len(files)} file(s)")

    n_used = 0
    units_seen = Counter()
    for fname in files:
        path = os.path.join(adir, fname)
        try:
            with open(path, "rb") as fh:
                parsed = ds.parse_dyna_ascii(fh.read())
        except Exception:
            continue
        if parsed is None:
            continue

        # ---- units: read the declared unit and convert to g -------------
        units = (parsed.get("units") or "").strip()
        factor = _units_to_g_factor(units)
        units_seen[units or "(none)"] += 1
        ns_data = parsed["ns_data"] / factor
        ew_data = parsed["ew_data"] / factor

        ev_id = (parsed.get("event_id") or "").strip()
        if not ev_id:
            fp = fname.split(".")
            if len(fp) >= 4:
                ev_id = fp[-4]

        stn = parsed["station"] or "UNK"
        if allowed and (ev_id, stn) not in allowed:
            continue

        ev_name = (parsed.get("event_name") or "").strip()
        if not ev_name or ev_name.lower() in ("none", "nan", "unknown"):
            ev_name = eid_to_name.get(ev_id, "") or ev_id or "Local"

        dt = parsed["dt"]
        up = fname.upper()
        multi = np.any(np.abs(ew_data) > 1e-12) or len(np.unique(ew_data)) > 1

        common = {
            "source_event": ev_id or "LOCAL",
            "event_name": ev_name,
            "station": stn,
            "dt": dt,
            "magnitude": parsed.get("magnitude"),
            "distance": parsed.get("hyp_dist") or parsed.get("epi_dist"),
            "vs30_val": parsed.get("vs30"),
            "source": "ARCHIVE",
        }

        if multi:
            comps.append({**common, "channel": "HNN", "acc": ns_data,
                          "pga": float(np.max(np.abs(ns_data)))})
            comps.append({**common, "channel": "HNE", "acc": ew_data,
                          "pga": float(np.max(np.abs(ew_data)))})
        else:
            if "HNE" in up or "EW" in up:
                ch, data = "HNE", ns_data
            elif "HNN" in up or "NS" in up:
                ch, data = "HNN", ns_data
            elif "HNZ" in up or "UD" in up:
                continue          # vertical: discarded, as in the pipeline
            else:
                ch, data = "HNN", ns_data
            comps.append({**common, "channel": ch, "acc": data,
                          "pga": float(np.max(np.abs(data)))})
        n_used += 1

    if verbose:
        print(f"     → {len(comps)} component file(s) from {n_used} archive file(s)")
        if units_seen:
            summary = ", ".join(f"{u}×{c}" for u, c in units_seen.items())
            print(f"     units declared: {summary}  → converted to g "
                  f"(except those already in g)")
    return comps


def download_components(p, jobs, allowed, eid_to_name, tmpdir, verbose=True):
    """Download the (event, station) jobs still missing from the archive."""
    out = []
    for k, (eid, stn) in enumerate(jobs, start=1):
        ev_name = eid_to_name.get(eid, eid)
        if verbose:
            print(f"\n  [{k}/{len(jobs)}] {ev_name} / {stn}")
        zdata = ds.download_esm_waveform(eid, stations=[stn])
        if zdata is None:
            print("      ⚠ download failed — skipped")
            continue
        res = ds.convert_esm_zip_to_peer(zdata, tmpdir, event_name=ev_name)
        res = [r for r in res if r["station"] == stn]
        if allowed:
            res = [r for r in res if (eid, r["station"]) in allowed]
        if not res:
            print("      ⚠ nothing usable in the archive — skipped")
            continue
        for r in res:
            r["source_event"] = eid
            r["source"] = "ESM"
            if not (r.get("event_name") or "").strip():
                r["event_name"] = ev_name
        out.extend(res)
        if verbose:
            print(f"      ✓ {len(res)} component file(s)")
    return out


# ---------------------------------------------------------------------------
# STEP 5 — pair HNN+HNE and compute RotD50 (same as download_seeds.py)
# ---------------------------------------------------------------------------

def build_candidates(components, score_freq, p, verbose=True, cache_path=None):
    """Group components into station pairs and compute the RotD50 of each pair.

    The RotD50 is expensive (pyrotd spawns worker processes), so the results are
    cached in ``cache_path`` (an ``.npz`` keyed by event|station) and reused on
    the next run with the same frequency grid.
    """
    groups = defaultdict(dict)
    for c in components:
        groups[(c["source_event"], c["station"])][c["channel"]] = c

    cache = {}
    if cache_path and os.path.exists(cache_path):
        try:
            with np.load(cache_path, allow_pickle=False) as z:
                if "freq" in z and np.allclose(z["freq"], score_freq):
                    cache = {k: z[k] for k in z.files if k != "freq"}
                    if verbose:
                        print(f"  ✓ RotD50 cache: {len(cache)} spectra from "
                              f"'{os.path.basename(cache_path)}'")
        except Exception:
            cache = {}

    candidates = []
    n_tot = len(groups)
    n_new = 0
    for idx, ((ev_id, stn), pair) in enumerate(groups.items(), start=1):
        if "HNN" not in pair or "HNE" not in pair:
            continue
        ns, ew = pair["HNN"], pair["HNE"]
        if abs(ns["dt"] - ew["dt"]) > 1e-6 or len(ns["acc"]) != len(ew["acc"]):
            if verbose:
                print(f"  ⚠ {stn}: dt/npts mismatch between HNN and HNE — skipped")
            continue

        key = f"{ev_id}|{stn}"
        rotd50 = cache.get(key)
        if rotd50 is None:
            try:
                rotd50, _, _ = ds.compute_rotd50(ns["acc"], ew["acc"], ns["dt"],
                                                 score_freq, damping=5,
                                                 full_output=False)
                n_new += 1
            except Exception as exc:
                print(f"  ⚠ RotD50 failed for {stn}: {exc}")
                continue
            cache[key] = np.asarray(rotd50, dtype=float)

        candidates.append({
            "station": stn,
            "event_id": ev_id,
            "event_name": ns.get("event_name", ev_id),
            "magnitude": ns.get("magnitude") or p["mag"],
            "distance": ns.get("distance") or p["scenario_hyp"],
            "vs30_val": ns.get("vs30_val") or p["vs30"],
            "acc_ns": ns["acc"],
            "acc_ew": ew["acc"],
            "dt": ns["dt"],
            "rotd50": np.asarray(rotd50, dtype=float),
            "pga_ns": float(np.max(np.abs(ns["acc"]))),
            "pga_ew": float(np.max(np.abs(ew["acc"]))),
        })
        if verbose:
            print(f"  [{idx:>3}/{n_tot}] RotD50  {stn:<12s} "
                  f"M{float(candidates[-1]['magnitude']):.1f}  "
                  f"R={float(candidates[-1]['distance']):.0f} km"
                  + ("  (cached)" if key in cache and n_new == 0 else ""))

    if cache_path and n_new:
        try:
            os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
            np.savez_compressed(cache_path, freq=score_freq, **cache)
            if verbose:
                print(f"  ✓ RotD50 cache updated ({n_new} new spectrum(s)) → "
                      f"{cache_path}")
        except Exception as exc:
            if verbose:
                print(f"  ⚠ could not write the RotD50 cache: {exc}")

    # deterministic order: closest to the target first (used only as a tie-break)
    candidates.sort(key=lambda c: (abs(float(c["magnitude"]) - p["mag"])
                                   + abs(float(c["distance"]) - p["scenario_hyp"]) / 50.0,
                                   c["event_id"], c["station"]))
    return candidates


# ---------------------------------------------------------------------------
# STEP 6 — ensemble selection
# ---------------------------------------------------------------------------

def select(pairs, score_target, score_freq, n_select, s_min, s_max, seed=0,
           mean_lower=None, mean_upper=None, use_alpha=True):
    """Run the ensemble optimiser and return the selected pairs + scales.

    ``use_alpha`` first normalises every spectrum with the download_seeds
    amplitude factor ``alpha = mean(Target)/mean(RotD50)``; the optimiser then
    searches the extra factor ``s`` in ``[s_min, s_max]``.  The total factor
    applied to the waveform is therefore ``alpha * s``.
    """
    valid = score_target > 0

    base = []
    for c in pairs:
        a = float(c.get("alpha", 1.0)) if use_alpha else 1.0
        base.append(np.asarray(c["rotd50"], dtype=float) * a)
    spectra = np.vstack(base)
    weights = ds.frequency_weights(score_freq)

    ens = es.select_ensemble(spectra, score_target, n_select,
                             weights=weights, valid_mask=valid,
                             s_min=s_min, s_max=s_max,
                             mean_lower=mean_lower, mean_upper=mean_upper,
                             seed=seed, verbose=True)

    chosen = []
    for idx, s in zip(ens["indices"], ens["scales"]):
        c = dict(pairs[idx])                 # shallow copy
        a = float(c.get("alpha", 1.0)) if use_alpha else 1.0
        c["alpha"] = a
        c["s_ensemble"] = float(s)
        c["scale_total"] = float(a * s)      # factor written into the .acc / .tgt
        c["scale"] = float(a * s)
        c["ens_scale"] = float(a * s)        # shown as 's' in the text report
        c["scaled_sa"] = np.asarray(c["rotd50"], dtype=float) * float(a * s)
        # shape-only diagnostic (amplitude-matched), for the report only
        mspe_amp, alpha_amp, _ = ds.compute_amplitude_matched_mspe(
            c["rotd50"], score_target, score_freq, valid)
        c["mspe_amp"] = mspe_amp
        c["alpha_amp"] = alpha_amp
        chosen.append(c)

    # distance of the ensemble mean from the target (unweighted, for reporting)
    ratio = np.asarray(ens["ratio"])[valid]
    ens["mean_abs_dev_pct"] = float(np.mean(np.abs(ratio - 1.0)) * 100.0)
    ens["max_abs_dev_pct"] = float(np.max(np.abs(ratio - 1.0)) * 100.0)
    return chosen, ens


# ---------------------------------------------------------------------------
# STEP 7 — outputs
# ---------------------------------------------------------------------------

CSV_FIELDS = ["pair", "station", "event_id", "event_name", "magnitude",
              "distance_km", "vs30", "alpha", "s_ensemble", "scale_total",
              "file_hnn", "file_hne"]


def write_outputs(out_dir, chosen, ens, p, args, score_freq, score_target,
                  valid_mask, tier_log, mean_lower=None, mean_upper=None):
    """Write .acc / .tgt / csv / report / figure. Returns the report path."""
    acc_dir = os.path.join(out_dir, "acc")
    tgt_dir = os.path.join(out_dir, "rot50")
    os.makedirs(acc_dir, exist_ok=True)
    os.makedirs(tgt_dir, exist_ok=True)

    rows = []
    for k, c in enumerate(chosen, start=1):
        tag = f"ens{k:03d}_{c['station']}"
        f_ns = f"{tag}_HNN.acc"
        f_ew = f"{tag}_HNE.acc"
        s = float(c["scale_total"])          # alpha * s, as in download_seeds
        ds.write_peer_acc(os.path.join(acc_dir, f_ns), c["event_name"],
                          c["station"], "HNN", c["acc_ns"] * s, c["dt"])
        ds.write_peer_acc(os.path.join(acc_dir, f_ew), c["event_name"],
                          c["station"], "HNE", c["acc_ew"] * s, c["dt"])

        # per-record RotD50, scaled by the same factor as the waveforms
        ds.write_tgt_spectrum(os.path.join(tgt_dir, f"rot50_{c['station']}.tgt"),
                              c["station"], score_freq, c["scaled_sa"], damping=5)
        c["file_hnn"], c["file_hne"] = f_ns, f_ew

        rows.append({
            "pair": f"E{k:03d}",
            "station": c["station"],
            "event_id": c["event_id"],
            "event_name": c["event_name"],
            "magnitude": round(float(c["magnitude"]), 2),
            "distance_km": round(float(c["distance"]), 1),
            "vs30": round(float(c["vs30_val"])),
            "alpha": round(float(c.get("alpha", 1.0)), 4),
            "s_ensemble": round(float(c.get("s_ensemble", 1.0)), 4),
            "scale_total": round(s, 4),
            "file_hnn": f_ns,
            "file_hne": f_ew,
        })

    csv_path = os.path.join(out_dir, "seeds_ensemble.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        w.writerows(rows)

    # ---- diagnostics -------------------------------------------------
    spectra = np.vstack([c["rotd50"] for c in chosen])
    scales = np.array([c["scale"] for c in chosen])

    # ---- traced factor ranges (alpha, s, total) -----------------------
    a_sel = np.array([c.get("alpha", 1.0) for c in chosen])
    s_sel = np.array([c.get("s_ensemble", 1.0) for c in chosen])
    t_sel = np.array([c["scale_total"] for c in chosen])
    if np.allclose(s_sel, 1.0):
        factor_lines = [f"scale factor alpha = {a_sel.min():.3f} – {a_sel.max():.3f}"
                        f"   (median {np.median(a_sel):.3f})"]
    else:
        factor_lines = [f"alpha = {a_sel.min():.3f} – {a_sel.max():.3f}"
                        f"   s = {s_sel.min():.3f} – {s_sel.max():.3f}",
                        f"total factor = {t_sel.min():.3f} – {t_sel.max():.3f}"]
    n_big = int(np.sum(a_sel > 5.0))
    if n_big:
        factor_lines.append(f"! {n_big}/{len(a_sel)} records with alpha > 5 "
                            f"(strong amplification)")
        print(f"  ⚠ {n_big}/{len(a_sel)} selected records need alpha > 5: they are "
              f"much weaker than the target")

    diag = es.ensemble_diagnostics(spectra, score_freq, score_target, scales,
                                   weights=ds.frequency_weights(score_freq),
                                   valid_mask=valid_mask, tol=args.mean_tol,
                                   mean_lower=mean_lower,
                                   mean_upper=mean_upper)

    lines = es.format_ensemble_report(
        diag, chosen,
        title=f"{p['scenario_name']} / {p['gmpe_code']} — "
              f"{args.n_spectra} spectra, s ∈ [{args.min_scale:g}, {args.max_scale:g}]",
        s_min=args.min_scale, s_max=args.max_scale)

    # header block with the run conditions
    head = ["=" * 78,
            "  ENSEMBLE SELECTION — run summary",
            f"  Generated:        {datetime.now():%Y-%m-%d %H:%M:%S}",
            f"  Config:           {p['config']}",
            f"  Target spectrum:  {p['target_path']}",
            "  Units:            accelerograms gal (cm/s²) → g; "
            "target in g; all spectra in g",
            f"  Scenario:         M{p['mag']}  depth={p['depth']} km  "
            f"Epi={p['epi']} km  R_hyp={p['scenario_hyp']:.1f} km  "
            f"Vs30={p['vs30']}  rake={p['rake']} → {p['faulting']}",
            f"  Spectra selected: {len(chosen)} (= {2*len(chosen)} .acc files)",
            *[f"  {ln}" for ln in factor_lines],
            f"  Solver:           {'exhaustive' if ens.get('exhaustive') else 'greedy + 1-swap + ILS'}",
            "",
            "  Search log:", ]
    for t in tier_log:
        head.append(f"    {t['label']:<52} {t['n']:>5}  {t['status']}")
    head.append("")
    if mean_lower is not None or mean_upper is not None:
        band = (f"[{mean_lower:g}, {mean_upper:g}]"
                if mean_lower is not None and mean_upper is not None
                else (f">= {mean_lower:g}" if mean_lower is not None
                      else f"<= {mean_upper:g}"))
        head.append(f"  Code check:       mean/target {band} × target → "
                    f"{'SATISFIED' if ens.get('feasible') else 'NOT SATISFIED'}"
                    f" (residual {ens.get('max_violation_pct', 0.0):.2f} %)")
        head.append("")

    report_path = os.path.join(out_dir, "ensemble_report.txt")
    with open(report_path, "w") as fh:
        fh.write("\n".join(head) + "\n")
        fh.write("\n".join(lines) + "\n")

    for line in head + lines:
        print(line)
    print(f"  ✓ report: {report_path}")

    # mean / target table
    mt_path = os.path.join(out_dir, "mean_target.csv")
    with open(mt_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["freq_hz", "period_s", "target_sa_g", "mean_sa_g",
                    "ratio", "sigma_ln"])
        for k in np.flatnonzero(valid_mask):
            fk = float(score_freq[k])
            w.writerow([f"{fk:.5f}", f"{1.0/fk:.5f}",
                        f"{diag['target'][k]:.6e}", f"{diag['mean'][k]:.6e}",
                        f"{diag['ratio'][k]:.5f}", f"{diag['sigma_ln'][k]:.5f}"])
    print(f"  ✓ mean vs target: {mt_path}")

    fig_path = os.path.join(out_dir, "ensemble_mean.png")
    es.plot_ensemble_mean(score_freq, score_target, spectra, scales, fig_path,
                          title=f"Ensemble mean vs target — "
                                f"{p['scenario_name']} / {p['gmpe_code']}",
                          mean_lower=mean_lower, mean_upper=mean_upper,
                          stats=diag, extra_lines=factor_lines)
    print(f"  ✓ figure: {fig_path}")
    for ln in factor_lines:
        print(f"  ✓ {ln}")

    return report_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Select N accelerograms whose scaled mean RotD50 matches a "
                    "target spectrum (reads the same config JSON as download_seeds.py).")
    ap.add_argument("config", help="Path to the download_seeds-style config JSON")
    ap.add_argument("--n-spectra", type=int, default=N_SPECTRA_DEFAULT, metavar="N",
                    help=f"Number of spectra to select; 1 spectrum = 1 station pair "
                         f"(HNN+HNE) = 2 .acc files (default {N_SPECTRA_DEFAULT}; "
                         f"{N_SPECTRA_ASCE_HINT}+ recommended to satisfy the code band)")
    ap.add_argument("--max-scale", type=float, default=MAX_SCALE_DEFAULT,
                    help=f"Upper bound of the scale factor (default {MAX_SCALE_DEFAULT:g})")
    ap.add_argument("--min-scale", type=float, default=MIN_SCALE_DEFAULT,
                    help=f"Lower bound of the ensemble factor s_i "
                         f"(default {MIN_SCALE_DEFAULT:g})")
    ap.add_argument("--scale-mode", default="alpha",
                    choices=["alpha", "alpha+ensemble", "ensemble"],
                    help="Per-record factor: alpha only (default, i.e. "
                         "mean(Target)/mean(RotD50) exactly as download_seeds.py), "
                         "alpha*s (adds the bounded ensemble factor), or s only")
    ap.add_argument("--force-scale", action="store_true",
                    help=f"Allow --max-scale above the hard limit ({MAX_SCALE_HARD:g})")
    ap.add_argument("--pool-size", type=int, default=POOL_DEFAULT, metavar="M",
                    help="Candidate station pairs entering the search "
                         "(default 0 = auto: max(2*N, 40))")
    ap.add_argument("--mean-tol", type=float, default=MEAN_TOL_DEFAULT,
                    help=f"Tolerance used in the mean/target checks "
                         f"(default {MEAN_TOL_DEFAULT:g} = ±10%%)")
    ap.add_argument("--mean-band", default=f"{MEAN_BAND_DEFAULT:g}", metavar="R",
                    help="HARD band on mean/target at every frequency "
                         "(ASCE 7-16 / EC8 style): mean ∈ [1-R, 1+R] × target. "
                         f"Default {MEAN_BAND_DEFAULT:g} (±10%%); 'none' disables.")
    ap.add_argument("--mean-lower", type=float, default=None, metavar="R",
                    help="Hard lower bound on mean/target (overrides --mean-band "
                         "on that side; e.g. 0.9)")
    ap.add_argument("--mean-upper", type=float, default=None, metavar="R",
                    help="Hard upper bound on mean/target (overrides --mean-band "
                         "on that side; e.g. 1.1)")
    ap.add_argument("--no-download", action="store_true",
                    help="Never query/download ESM: use only Seed/{scenario}/")
    ap.add_argument("--dry-run", action="store_true",
                    help="Search and rank only — no download, no output files")
    ap.add_argument("--outdir", default=None,
                    help="Output directory (default Ensemble{SUFFIX}/)")
    ap.add_argument("--seed", type=int, default=0, help="Random seed (default 0)")
    args = ap.parse_args()

    args.min_scale, args.max_scale = check_scale_bounds(
        args.min_scale, args.max_scale, args.force_scale)
    if args.n_spectra < 1:
        raise SystemExit("❌ --n-spectra must be >= 1")
    mean_lower, mean_upper = parse_mean_bounds(args)

    # per-record factor: F = alpha * s   (alpha as in download_seeds.py)
    use_alpha = args.scale_mode in ("alpha+ensemble", "alpha")
    if args.scale_mode == "alpha":
        s_lo_eff, s_hi_eff = 1.0, 1.0     # alpha only → download_seeds behaviour
    else:
        s_lo_eff, s_hi_eff = args.min_scale, args.max_scale

    # automatic candidate pool: the band needs room around the selected set
    if args.pool_size <= 0:
        args.pool_size = max(2 * args.n_spectra, POOL_MIN)

    if (mean_lower is not None or mean_upper is not None) \
            and args.n_spectra < N_SPECTRA_ASCE_HINT:
        print("─" * 70)
        print(f"⚠ Only {args.n_spectra} spectra requested: the ASCE/EC8-style "
              f"band is rarely reachable with small sets.")
        print(f"  Rule of thumb: at least {N_SPECTRA_ASCE_HINT} RotD50 spectra. "
              f"Use --n-spectra {N_SPECTRA_ASCE_HINT} (or more).")
        print("─" * 70)

    # ------------------------------------------------------------------
    # STEP 1 — config + target spectrum
    # ------------------------------------------------------------------
    print("─" * 70)
    print("STEP 1 ── config JSON + target spectrum")
    print("─" * 70)
    p = load_scenario(args.config)
    print(f"  Config:    {p['config']}")
    print(f"  Scenario:  M{p['mag']}  depth={p['depth']} km  Epi={p['epi']} km  "
          f"R_hyp={p['scenario_hyp']:.1f} km  Vs30={p['vs30']}  "
          f"rake={p['rake']} → {p['faulting']}")
    print(f"  Target:    {p['target_path']}")
    if not os.path.exists(p["target_path"]):
        raise SystemExit(f"❌ target spectrum not found: {p['target_path']}\n"
                         f"   Run compute_targetspectra.py first.")
    target_freq, target_amp = ds.read_target_spectrum(p["target_path"])

    # scoring grid (identical to the pipeline: 20 log-spaced points)
    score_freq = np.logspace(np.log10(ds.FREQ_MIN), np.log10(ds.FREQ_MAX),
                             N_SCORE_FREQ)
    score_target = ds.interpolate_to_target(target_freq, target_amp, score_freq)
    valid_mask = score_target > 0

    print(f"  Selection: {args.n_spectra} spectra, s ∈ "
          f"[{s_lo_eff:g}, {s_hi_eff:g}], "
          f"pool {args.pool_size} pairs")
    factor_txt = {"alpha": "alpha = mean(Target)/mean(RotD50)  (download_seeds.py)",
                  "alpha+ensemble": "alpha × s  (alpha = mean(Target)/mean(RotD50))",
                  "ensemble": "s only (no alpha normalisation)"}[args.scale_mode]
    print(f"  Scaling:   {factor_txt}")
    if args.scale_mode == "alpha" and (args.max_scale != MAX_SCALE_DEFAULT
                                       or args.min_scale != MIN_SCALE_DEFAULT):
        print(f"             (--min-scale/--max-scale ignored in alpha mode: "
              f"alpha already normalises each record to the target level)")
    if mean_lower is not None or mean_upper is not None:
        band_txt = (f"[{mean_lower:g}, {mean_upper:g}]"
                    if mean_lower is not None and mean_upper is not None
                    else (f">= {mean_lower:g}" if mean_lower is not None
                          else f"<= {mean_upper:g}"))
        print(f"  Code check: mean/target ∈ {band_txt} × target at every "
              f"frequency (ASCE/EC8 style, HARD)")
    else:
        print("  Code check: disabled (soft least-squares fit only)")

    out_dir = args.outdir or f"Ensemble{p['suffix']}"
    os.makedirs(out_dir, exist_ok=True)
    rotd50_cache = os.path.join(out_dir, "rotd50_cache.npz")

    # ------------------------------------------------------------------
    # STEP 2 — candidate search
    # ------------------------------------------------------------------
    print("─" * 70)
    print("STEP 2 ── ESM candidate search (same tiers as download_seeds)")
    print("─" * 70)

    max_records = max(2 * args.pool_size, 2 * args.n_spectra)
    allowed = set()
    tier_log = []
    eid_to_name = {}

    if args.no_download:
        print("  --no-download: search skipped, the archive is used as-is")
    else:
        records, tier_log = tiered_search(p, max_records)
        records = rank_records(records, p, max_records)
        print(f"\n  {len(records)} channel record(s) selected for download")
        for r in records:
            eid = r.get("esm_event_id", "")
            stn = r.get("station_code", "")
            if eid and stn:
                allowed.add((eid, stn))
            if eid:
                eid_to_name[eid] = r.get("event_source_name", "") or eid
        print(f"  {len(allowed)} (event, station) pairs allowed, "
              f"{len(eid_to_name)} events")

        if not allowed:
            print("  ⚠ the ESM search returned nothing — falling back to the "
                  "archive")
            args.no_download = True

    if args.dry_run:
        print("\n" + "=" * 70)
        print("DRY RUN — search/ranking only, nothing downloaded or written")
        print("=" * 70)
        for (eid, stn) in sorted(allowed)[:40]:
            print(f"  {eid:<28} {stn}")
        if len(allowed) > 40:
            print(f"  ... and {len(allowed) - 40} more")
        return

    # ------------------------------------------------------------------
    # STEP 3 — waveforms (archive + missing downloads)
    # ------------------------------------------------------------------
    print("─" * 70)
    print("STEP 3 ── waveforms (archive first, ESM for the rest)")
    print("─" * 70)

    components = read_archive(p, allowed, eid_to_name)
    have = {(c["source_event"], c["station"]) for c in components}

    tmpdir = None
    if not args.no_download and allowed:
        jobs = sorted(allowed - have)
        if jobs:
            tmpdir = tempfile.mkdtemp(prefix="ens_dl_")
            components += download_components(p, jobs, allowed, eid_to_name,
                                              tmpdir)
        else:
            print("  ✓ every (event, station) pair is already in the archive")

    if not components:
        raise SystemExit("❌ no waveform available — run download_seeds.py first "
                         "or drop --no-download")

    n_arch = sum(1 for c in components if c.get("source") == "ARCHIVE")
    print(f"\n  total: {len(components)} component files "
          f"({n_arch} from the archive, {len(components) - n_arch} downloaded)")

    # ------------------------------------------------------------------
    # STEP 4 — HNN + HNE → RotD50
    # ------------------------------------------------------------------
    print("─" * 70)
    print("STEP 4 ── RotD50 of each HNN+HNE station pair")
    print("─" * 70)
    candidates = build_candidates(components, score_freq, p,
                                  cache_path=rotd50_cache)
    if not candidates:
        raise SystemExit("❌ no complete station pair (HNN + HNE) available")

    # ---- units sanity check (target is in g) ---------------------------
    sa_peak = max(float(np.max(c["rotd50"])) for c in candidates)
    print(f"  peak RotD50 = {sa_peak:.3f} g   "
          f"(target peak = {float(np.max(score_target)):.3f} g)")
    if sa_peak > 10.0:
        print("  ⚠ implausible amplitude in g: the accelerograms look like they "
              "are still in cm/s² (gal). Check the UNITS field of the archive.")

    # keep the pool closest to the target in M–R (deterministic)
    if args.pool_size and len(candidates) > args.pool_size:
        candidates = candidates[:args.pool_size]
    print(f"\n  {len(candidates)} station pair(s) enter the selection")

    # ---- download_seeds amplitude factor -------------------------------
    # alpha_i = mean(Target)/mean(RotD50_i), identical to the factor applied by
    # download_seeds.py (same function, same scoring grid)
    for c in candidates:
        _, alpha, _ = ds.compute_amplitude_matched_mspe(
            c["rotd50"], score_target, score_freq, valid_mask)
        c["alpha"] = float(alpha)
    alphas = np.array([c["alpha"] for c in candidates])
    print(f"  alpha = mean(Target)/mean(RotD50): "
          f"{alphas.min():.3f} – {alphas.max():.3f} "
          f"(median {np.median(alphas):.3f})  — as in download_seeds.py")

    n_select = min(args.n_spectra, len(candidates))
    if n_select < args.n_spectra:
        print(f"  ⚠ only {n_select} pair(s) available — selecting all of them")

    # ------------------------------------------------------------------
    # STEP 5 — ensemble (mean-spectrum) selection
    # ------------------------------------------------------------------
    print("─" * 70)
    print("STEP 5 ── ensemble selection: scaled mean vs target")
    print("─" * 70)
    chosen, ens = select(candidates, score_target, score_freq, n_select,
                         s_lo_eff, s_hi_eff, seed=args.seed,
                         mean_lower=mean_lower, mean_upper=mean_upper,
                         use_alpha=use_alpha)

    print(f"\n  ✅ {len(chosen)} spectra selected "
          f"({2*len(chosen)} waveform files)")
    print(f"     mean-vs-target MSPE : {ens['mspe_pct']:.4f} %")
    print(f"     average |mean/T−1|  : {ens['mean_abs_dev_pct']:.2f} %"
          f"   (worst {ens['max_abs_dev_pct']:.2f} %)")
    a_sel = np.array([c["alpha"] for c in chosen])
    s_sel = np.array([c.get("s_ensemble", 1.0) for c in chosen])
    t_sel = np.array([c["scale_total"] for c in chosen])
    print(f"     factors             : alpha {a_sel.min():.3f}–{a_sel.max():.3f}"
          f"  ×  s {s_sel.min():.3f}–{s_sel.max():.3f}"
          f"  =  total {t_sel.min():.3f}–{t_sel.max():.3f}")
    if mean_lower is not None or mean_upper is not None:
        if ens.get("feasible"):
            print("     code check          : ✓ satisfied "
                  f"(`{ens.get('penalty_iterations', 0)}` constraint pass(es))")
        else:
            print("     code check          : ⚠ NOT satisfied — residual "
                  f"violation {ens.get('max_violation_pct', 0.0):.2f} %")
            print("       → try a larger --pool-size, a larger --n-spectra, "
                  "a smaller --min-scale, or a wider --mean-band")

    # ------------------------------------------------------------------
    # STEP 6 — outputs
    # ------------------------------------------------------------------
    print("─" * 70)
    print(f"STEP 6 ── outputs → {out_dir}/")
    print("─" * 70)
    os.makedirs(out_dir, exist_ok=True)
    write_outputs(out_dir, chosen, ens, p, args, score_freq, score_target,
                  valid_mask, tier_log, mean_lower=mean_lower,
                  mean_upper=mean_upper)

    print(f"\n  acc/          {2*len(chosen)} waveform files (scaled by s_i)")
    print(f"  rot50/        {len(chosen)} RotD50 .tgt files (unscaled)")
    print(f"  seeds_ensemble.csv, ensemble_report.txt, ensemble_mean.png, "
          f"mean_target.csv")

    if tmpdir:
        shutil.rmtree(tmpdir, ignore_errors=True)

    print("\n" + "=" * 70)
    print("ALL DONE")
    print("=" * 70)


if __name__ == "__main__":
    main()
