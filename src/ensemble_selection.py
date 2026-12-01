#!/usr/bin/env python3
"""
ensemble_selection.py — Target-compatible selection of a SET of RotD50 spectra.

Purpose
=======

The selection problem is *set level*, not record level: the requirement is that
the **mean** of the selected (and individually scaled) response spectra matches
a target spectrum.  Ranking each accelerogram against the target on its own —
what a per-record MSPE sort does — cannot guarantee that, because the mean is a
property of the ensemble.

Each "spectrum" handled here is the RotD50 of one station pair, i.e. the two
horizontal components (HNN + HNE) are combined into a single rotated-median
spectrum exactly as in ``download_seeds.py`` (``compute_rotd50`` →
``signal_analysis.mytools.rotresp``).  This module only works on the resulting
spectra; it never looks at the time series.

Problem statement
=================

Given candidate spectra :math:`S_i(T_k)` (i = 1..n, k = 1..m), a target
:math:`S_T(T_k)`, weights :math:`w_k` and per-record scale factors
:math:`s_i \\in [s_{min}, s_{max}]`, minimise

.. math::

    J(s, \\mathcal{S}) = \\sum_k w_k \\left(
        \\frac{ \\frac{1}{N}\\sum_{i \\in \\mathcal{S}} s_i S_i(T_k) }{ S_T(T_k) } - 1
    \\right)^2

which is the weighted mean squared *relative* error of the ensemble mean.  Times
100 it is exactly the MSPE definition used elsewhere in the pipeline.

The problem has two coupled parts:

* **selection** — combinatorial (choose N of n spectra), NP-hard in general;
* **scaling**   — for a fixed selection, a box-constrained convex QP.

Algorithm
=========

1. **Quadratic expansion** (once, O(n²m) time / O(n²) memory):
   for a fixed cardinality N,

       J = s_T · (G0 / N²) · s − 2 · s · (c0 / N) + const

   with ``G0[i,j] = Σ_k w_k S_i,k S_j,k / S_T,k²`` and
   ``c0[i] = Σ_k w_k S_i,k / S_T,k``.

2. **Greedy forward build** — repeatedly add the candidate giving the largest
   decrease of J when its own scale is set to its closed-form optimum (clipped
   to ``[s_min, s_max]``).  O(n) per step thanks to the precomputed Gram matrix.

3. **Exact 1-swap local search** — for every (selected record, unselected
   candidate) pair the change in J is evaluated in closed form, *including* the
   optimal scale of the incoming record.  The best improving swap is applied,
   then the scales are re-optimised.  Repeats until no swap improves J.

4. **Projected coordinate descent on the scales** — exact line search per
   coordinate on a convex box-constrained QP, so for a fixed set the scales are
   globally optimal (not just a heuristic).

Depending on the pool size the result is either the global optimum (small pools,
after enough swap iterations) or a very good local optimum with a mean spectrum
that is typically within a few percent of the target.

Notes / extensions
==================

* A hard constraint on the dispersion of the ensemble, ``σ_ln(T_k) ≤ σ_max``,
  makes the problem non-convex; it is therefore **reported** (see
  :func:`ensemble_diagnostics`) rather than enforced.  Tighten the scale range
  or the pool to reduce the scatter.
* The same formulation solves the MILP version of the problem (binary ``x_i``,
  deviation variables, big-M rows); this implementation avoids that dependency
  and is several orders of magnitude faster for the pool sizes used here.

Code check (ASCE 7-16 / EC8 style)
==================================

By default the objective above is a *soft* weighted least-squares fit.  Passing
``mean_lower`` and/or ``mean_upper`` turns the check

    mean_lower  <=  mean_i[ s_i S_i(T_k) ] / S_T(T_k)  <=  mean_upper

into a **hard requirement at every scoring frequency** — i.e. the ASCE 7-16
§16.2.2 / EC8 §3.2.3.1.3-style rule "the average spectrum shall not deviate
from the target by more than a given tolerance at any period".  The usual
preset is ``mean_lower = 0.9``, ``mean_upper = 1.1`` (±10 %).

Because the mean is affine in the scale factors, these constraints keep the
fixed-set problem convex.  They are handled with an **active-set quadratic
penalty**: on the violated frequencies the hinge is exactly a quadratic, so
the objective becomes

    J + Σ_{k ∈ active} μ_k ( q_k − r_k )² ,      q_k = mean/T,  r_k = bound

which has the same (G, c) structure as J.  The solution is re-optimised, the
active set is recomputed, and μ is multiplied by 10 at each pass (a standard
smoothing of the exact penalty).  When the bounds cannot be met (pool too
small, ``s_min`` too high, N too small) the returned ``feasible`` flag is
False and ``max_violation_pct`` quantifies it — never silently ignored.
"""

from __future__ import annotations

import itertools
from math import comb

import numpy as np

__all__ = [
    "frequency_weights",
    "select_ensemble",
    "ensemble_diagnostics",
    "format_ensemble_report",
    "plot_ensemble_mean",
]

# Coordinate-descent control
_CD_MAX_SWEEPS = 60
_CD_TOL = 1e-11


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def frequency_weights(frequencies, band_low=1.0, band_high=10.0,
                      weight_in=3.0, weight_out=1.0):
    """Emphasis weights over frequency (same convention as ``download_seeds``).

    Frequencies inside ``[band_low, band_high]`` get ``weight_in``, outside get
    ``weight_out``.  The default (3:1 over 1–10 Hz) matches the per-record MSPE
    scoring already used in the pipeline.
    """
    f = np.asarray(frequencies, dtype=float)
    w = np.full(f.shape, float(weight_out), dtype=float)
    w[(f >= band_low) & (f <= band_high)] = float(weight_in)
    return w


def _normalise(w, m):
    """Return weights summing to 1 (``np.average`` semantics)."""
    if w is None:
        return np.full(m, 1.0 / m)
    w = np.asarray(w, dtype=float).ravel()
    tot = float(w.sum())
    if tot <= 0:
        return np.full(m, 1.0 / m)
    return w / tot


def _clip(x, lo, hi):
    return lo if x < lo else (hi if x > hi else x)


def _rel_tol(F):
    """Improvement threshold: relative to the current objective magnitude.

    A near-zero absolute tolerance makes the swap loop chase numerical noise
    and run to ``max_swap_iter`` every time, which dominates the runtime for
    large sets.
    """
    return max(1e-9, 1e-6 * abs(float(F)))


# ---------------------------------------------------------------------------
# Core: ensemble selection
# ---------------------------------------------------------------------------

def select_ensemble(spectra, target, n_select, weights=None, valid_mask=None,
                    s_min=1.0, s_max=2.0, max_swap_iter=150, tol=1e-9,
                    n_restarts=5, n_ils=6, n_ils_perturb=2, max_enumerate=20000,
                    mean_lower=None, mean_upper=None, penalty_weight=1e4,
                    penalty_iter=5, seed=0, verbose=True):
    """Select ``n_select`` spectra (with scales in ``[s_min, s_max]``) whose
    scaled arithmetic mean best matches ``target``.

    Parameters
    ----------
    spectra : ndarray, shape (n_candidates, m)
        Candidate spectra sampled on the same grid as ``target``
        (e.g. RotD50 of each station pair).
    target : ndarray, shape (m,)
        Target spectrum (same units as ``spectra``).
    n_select : int
        Number of spectra to select (the number of station pairs).
    weights : ndarray, shape (m,), optional
        Frequency weights (default: :func:`frequency_weights`).
    valid_mask : ndarray of bool, shape (m,), optional
        Frequencies used in the misfit (default: ``target > 0``).
    s_min, s_max : float
        Allowed range for the per-record scale factor.  ``s_min=1`` means
        "amplification only".
    max_swap_iter : int
        Maximum number of swap iterations per local-search call.
    tol : float
        Minimum objective decrease accepted for a swap (in MSPE-fraction units).
    n_restarts : int
        Number of greedy constructions (the first is deterministic, the others
        are randomised) each followed by a 1-swap local search.
    n_ils : int
        Iterated-local-search rounds: randomly replace a few selected spectra,
        re-optimise and keep the result if it improves.
    n_ils_perturb : int
        Maximum number of spectra replaced in one ILS perturbation.
    max_enumerate : int
        If the number of possible subsets ``C(n, n_select)`` is at most this
        value (and ``n_select <= 12``) the search is exhaustive, i.e. globally
        optimal.
    mean_lower, mean_upper : float, optional
        Hard bounds on ``mean(S_i)/S_T`` **at every scoring frequency**
        (ASCE 7-16 / EC8 style code check).  ``None`` disables a side.  The
        usual preset is ``mean_lower=0.9``, ``mean_upper=1.1``.
    penalty_weight : float
        Initial weight ``μ`` of the quadratic penalty applied to the violated
        frequencies (scaled by 10 at each active-set pass).
    penalty_iter : int
        Maximum number of active-set passes used to enforce the bounds.
    seed : int
        Seed of the internal random generator (reproducibility).
    verbose : bool
        Print a compact progress log.

    Returns
    -------
    dict with keys

    ``indices``      list[int]  — selected row indices of ``spectra``
    ``scales``       ndarray    — optimal scale factor of each selected row
    ``mspe_pct``     float      — weighted MSPE (%) of the ensemble mean
    ``mspe_greedy_pct`` float   — MSPE (%) right after the greedy phase
    ``n_swap``       int        — number of swaps actually applied
    ``n_candidates`` int
    ``n_select``     int
    ``mean_spectrum`` ndarray, shape (m,) — scaled ensemble mean (nan outside mask)
    ``ratio``        ndarray, shape (m,) — mean/target (nan outside mask)
    ``sigma_ln``     ndarray, shape (m,) — ln-space dispersion (nan outside mask)
    ``feasible``     bool       — True when the mean/target bounds are met
    ``max_violation_pct`` float — residual violation of the bounds (percent)
    ``penalty_iterations`` int  — active-set passes actually used
    """
    S = np.asarray(spectra, dtype=float)
    if S.ndim != 2:
        raise ValueError("spectra must be a 2-D array (n_candidates, m)")
    T = np.asarray(target, dtype=float).ravel()
    n, m = S.shape
    if T.size != m:
        raise ValueError(f"target has {T.size} samples but spectra have {m}")
    if n == 0:
        raise ValueError("no candidate spectra")

    # ---- frequency selection & weights --------------------------------
    if valid_mask is None:
        valid_mask = T > 0
    valid_mask = np.asarray(valid_mask, dtype=bool).ravel()
    if valid_mask.size != m:
        raise ValueError("valid_mask must have the same length as target")
    if not np.any(valid_mask):
        raise ValueError("valid_mask selects no frequency")
    idx = np.flatnonzero(valid_mask)
    Sv = S[:, idx]
    Tv = T[idx]
    if np.any(Tv <= 0):
        raise ValueError("target must be positive inside valid_mask")

    w = _normalise(None if weights is None else np.asarray(weights)[idx], idx.size)

    n_select = int(n_select)
    if n_select <= 0:
        n_select = n
    n_select = min(n_select, n)

    s_lo, s_hi = float(s_min), float(s_max)
    if s_hi < s_lo:
        s_lo, s_hi = s_hi, s_lo
    if s_lo <= 0:
        s_lo = 1e-6

    # ---- quadratic coefficients (cardinality-independent) --------------
    # X[i, k] = S_i(T_k) / S_T(T_k)  →  G = X W X^T ,  c = X w
    # ``base_*`` hold the plain least-squares part; the constraint phase below
    # replaces G0 / c0 with base + penalty without touching the closures.
    X = Sv / Tv[None, :]
    Xw = X * w[None, :]                 # W X
    base_G = X @ Xw.T                   # (n, n)
    base_c = X @ w                      # (n,)
    G0 = base_G
    c0 = base_c
    dg0 = np.diag(G0).copy()
    dg0[dg0 <= 1e-300] = 1e-300         # guard against all-zero spectra

    # ---- objective helpers -------------------------------------------
    def objective(sel_arr, s_arr):
        """Exact weighted MSPE fraction for the current set (divisor = count)."""
        k = len(sel_arr)
        mean = (Sv[sel_arr] * s_arr[:, None]).sum(axis=0) / k
        r = mean / Tv - 1.0
        return float(np.sum(w * r * r))

    def refine_scales(sel_arr, s_arr, sweeps=_CD_MAX_SWEEPS):
        """Projected coordinate descent on the box-constrained QP (exact)."""
        k = len(sel_arr)
        s = np.asarray(s_arr, dtype=float).copy()
        for _ in range(int(sweeps)):
            max_step = 0.0
            for a, i in enumerate(sel_arr):
                # stationarity: G0[i, sel]·s = k * c0[i]
                num = c0[i] * k - (G0[i, sel_arr] @ s - s[a] * G0[i, i])
                new = _clip(num / G0[i, i], s_lo, s_hi)
                d = abs(new - s[a])
                if d > max_step:
                    max_step = d
                s[a] = new
            if max_step < _CD_TOL:
                break
        return s

    # ---- PHASE 1: greedy forward construction -------------------------
    def greedy_build(rng=None, rcl=1):
        """Forward greedy: add the candidate that most reduces J.

        ``rng=None`` gives the deterministic (best-candidate) greedy; otherwise
        the next record is drawn among the ``rcl`` best (randomised restart).
        """
        sel, slist = [], []
        for _ in range(n_select):
            k = len(sel) + 1
            if sel:
                sel_arr_ = np.asarray(sel, dtype=int)
                gy = G0[:, sel_arr_] @ np.asarray(slist)
            else:
                sel_arr_ = np.empty(0, dtype=int)
                gy = np.zeros(n)
            gh = k * c0 - gy
            t = np.clip(gh / dg0, s_lo, s_hi)
            dF = (t * t * dg0 - 2.0 * t * gh) / float(k * k)
            if sel_arr_.size:
                dF[sel_arr_] = np.inf
            avail = np.flatnonzero(np.isfinite(dF))
            if avail.size == 0:
                break
            if rng is None:
                j = int(avail[np.argmin(dF[avail])])
            else:
                top = avail[np.argsort(dF[avail])[:max(1, min(int(rcl), avail.size))]]
                j = int(top[0]) if (top.size == 1 or rng.random() < 0.65) \
                    else int(top[int(rng.integers(top.size))])
            sel.append(j)
            slist.append(float(t[j]))
            # re-optimise all scales after each addition (few sweeps suffice)
            slist = list(refine_scales(np.asarray(sel, dtype=int),
                                       np.asarray(slist), sweeps=15))
        return np.asarray(sel, dtype=int), np.asarray(slist, dtype=float)

    # ---- PHASE 2: exact 1-swap (exchange) local search --------------
    def local_search(sel_arr, s_arr):
        """Best-improvement swap search; each swap uses the optimal scale.

        For every selected record ``i`` and every unselected candidate ``j`` the
        change of J is available in closed form (see the module docstring), so
        a full neighbourhood is scanned in O(n_selected * n_candidates).
        """
        sel_arr = np.asarray(sel_arr, dtype=int).copy()
        s_arr = np.asarray(s_arr, dtype=float).copy()
        F = objective(sel_arr, s_arr)
        kk = len(sel_arr)
        n_swap = 0
        if kk == 0 or kk >= n:
            return sel_arr, s_arr, F, n_swap
        inv_k2 = 1.0 / float(kk * kk)
        for _ in range(max_swap_iter):
            gy = G0[:, sel_arr] @ s_arr          # (n,)
            u = gy - kk * c0                     # (n,) gradient reference
            best_gain, best_a, best_j, best_t = _rel_tol(F), -1, -1, s_lo
            for a in range(kk):
                i = sel_arr[a]
                F_minus = F + (s_arr[a] * s_arr[a] * G0[i, i]
                               - 2.0 * s_arr[a] * u[i]) * inv_k2
                gh = -u + s_arr[a] * G0[:, i]    # optimality term for j
                t = np.clip(gh / dg0, s_lo, s_hi)
                Fnew = F_minus + (t * t * dg0 - 2.0 * t * gh) * inv_k2
                Fnew[sel_arr] = np.inf           # never re-pick a selected row
                j = int(np.argmin(Fnew))
                if np.isfinite(Fnew[j]):
                    gain = F - float(Fnew[j])
                    if gain > max(best_gain, _rel_tol(F)):
                        best_gain, best_a, best_j, best_t = gain, a, j, float(t[j])
            if best_a < 0:
                break
            prev_sel, prev_s, prev_F = sel_arr.copy(), s_arr.copy(), F
            sel_arr[best_a] = best_j
            s_arr[best_a] = best_t
            s_arr = refine_scales(sel_arr, s_arr, sweeps=12)
            F = objective(sel_arr, s_arr)
            if F >= prev_F - _rel_tol(prev_F):    # no real gain → revert & stop
                sel_arr, s_arr, F = prev_sel, prev_s, prev_F
                break
            n_swap += 1
        return sel_arr, s_arr, F, n_swap

    # ---- PHASE 3: search (exhaustive when the pool is small) ---------
    rng = np.random.default_rng(int(seed))
    n_swap = 0
    n_combos = comb(n, n_select) if 0 < n_select <= n else 0
    do_exhaustive = (max_enumerate > 0 and n_select <= 12
                     and 0 < n_combos <= max_enumerate)

    def solve_full():
        """Full search under the CURRENT (G0, c0): exhaustive, or greedy+swap+ILS."""
        nonlocal n_swap
        if do_exhaustive:
            best_F, best_sel, best_s = np.inf, None, None
            for combo in itertools.combinations(range(n), n_select):
                a = np.asarray(combo, dtype=int)
                s_ = refine_scales(a, np.full(n_select, s_lo))
                F_ = objective(a, s_)
                if F_ < best_F:
                    best_F, best_sel, best_s = F_, a, s_
            if verbose:
                print(f"  [ensemble] exhaustive search over {n_combos} "
                      f"subset(s) → J={100.0 * best_F:.4f}%")
            return best_sel, best_s, best_F

        best = None
        n_starts = max(1, int(n_restarts))
        if n_select > 1:
            # large sets leave little freedom for swaps → fewer restarts
            n_starts = max(2, min(n_starts, int(round(60.0 / n_select)) + 1))
        for r in range(n_starts):
            if r == 0:
                sel0, s0 = greedy_build(None, 1)
            else:
                sel0, s0 = greedy_build(rng, max(2, min(8, n // 6)))
            sel1, s1, F1, ns = local_search(sel0, s0)
            n_swap += ns
            if best is None or F1 < best[2]:
                best = (sel1, s1, F1)
        sel1, s1, F1 = best
        if verbose:
            print(f"  [ensemble] {n_starts} greedy start(s) + "
                  f"1-swap: N={len(sel1)}  J={100.0 * F1:.4f}%  "
                  f"(scales {s1.min():.3f}–{s1.max():.3f})")

        # iterated local search: perturb a few members, re-optimise, keep if better
        kk = len(sel1)
        if 0 < kk < n and n_ils > 0:
            for _ in range(int(n_ils)):
                p = int(rng.integers(1, min(int(n_ils_perturb), kk) + 1))
                pool = np.setdiff1d(np.arange(n), sel1)
                if pool.size < p:
                    break
                trial = sel1.copy()
                pos = rng.choice(kk, size=p, replace=False)
                trial[pos] = rng.choice(pool, size=p, replace=False)
                ts = s1.copy()
                ts[pos] = s_lo
                ts = refine_scales(trial, ts)
                sel2, s2, F2, ns = local_search(trial, ts)
                n_swap += ns
                if F2 < F1 - _rel_tol(F1):
                    sel1, s1, F1 = sel2, s2, F2
            if verbose:
                print(f"  [ensemble] + {int(n_ils)} ILS round(s) → "
                      f"J={100.0 * F1:.4f}%")
        return sel1, s1, F1

    def solve_warm(sel0, s0):
        """Re-optimise an existing solution under the CURRENT (G0, c0).

        The scales are re-optimised *first*: when the objective changes (a new
        penalty term), a swap alone usually cannot improve because the current
        scales are no longer optimal for the new objective.
        """
        nonlocal n_swap
        s1 = refine_scales(sel0, s0, sweeps=25)
        sel1, s2, F1, ns = local_search(sel0, s1)
        n_swap += ns
        return sel1, s2, F1

    sel_arr, s_arr, F = solve_full()
    F_greedy = F

    # ---- PHASE 4: hard mean/target bounds (ASCE 7-16 / EC8 style) -----
    lo_r = None if mean_lower is None else float(mean_lower)
    hi_r = None if mean_upper is None else float(mean_upper)
    if lo_r is not None and hi_r is not None and lo_r > hi_r:
        raise ValueError("mean_lower must not exceed mean_upper")

    penalty_active = (lo_r is not None) or (hi_r is not None)
    feasible = True
    max_viol = 0.0
    n_pen_iter = 0

    if penalty_active:
        def viol_at(sel_, s_):
            """Return (q = mean/target, violation vs the bounds) for a state."""
            kk_ = len(sel_)
            q_ = (Sv[sel_] * s_[:, None]).sum(axis=0) / float(kk_) / Tv
            v_ = np.zeros(idx.size)
            if lo_r is not None:
                v_ = np.maximum(v_, lo_r - q_)
            if hi_r is not None:
                v_ = np.maximum(v_, q_ - hi_r)
            return q_, v_

        def key_of(state):
            """Lexicographic score: total squared violation, then fit (MSPE)."""
            _, v_ = viol_at(state[0], state[1])
            return (float(np.sum(v_ * v_)), float(state[2]))

        best_state = (sel_arr, s_arr, F)
        best_key = key_of(best_state)
        cur = best_state
        prev_active = None
        mu_it = float(penalty_weight)

        for it in range(max(1, int(penalty_iter))):
            q, v = viol_at(cur[0], cur[1])
            bad = np.flatnonzero(v > 1e-9)
            if bad.size == 0:
                break

            active = frozenset(int(x) for x in bad)
            if active == prev_active:
                mu_it *= 10.0          # same set twice → stiffen the penalty
            prev_active = active

            # exact quadratic penalty on the hinge-active frequencies
            Xa = X[:, bad] * np.sqrt(mu_it)
            cp = np.zeros(n)
            if lo_r is not None:
                al = bad[q[bad] < lo_r - 1e-9]
                if al.size:
                    cp += X[:, al] @ np.full(al.size, mu_it * lo_r)
            if hi_r is not None:
                ah = bad[q[bad] > hi_r + 1e-9]
                if ah.size:
                    cp -= X[:, ah] @ np.full(ah.size, mu_it * hi_r)

            G0 = base_G + Xa @ Xa.T
            c0 = base_c + cp
            dg0 = np.diag(G0).copy()
            dg0[dg0 <= 1e-300] = 1e-300

            # one warm start per pass from the current best state
            cand = solve_warm(best_state[0], best_state[1])

            # alternative strategy (first pass): emphasise the violated
            # frequencies in the plain least-squares weights and re-search from
            # scratch.  Cheap, and often reaches the band when the penalty
            # smoothing stalls.  Kept only if it is better lexicographically.
            if it == 0:
                w_alt = w.copy()
                w_alt[bad] *= 10.0
                w_alt = _normalise(w_alt, w_alt.size)
                G0 = X @ (X * w_alt[None, :]).T
                c0 = X @ w_alt
                dg0 = np.diag(G0).copy()
                dg0[dg0 <= 1e-300] = 1e-300
                alt = solve_full()
                if key_of(alt) < key_of(cand):
                    cand = alt
                    if verbose:
                        print("  [ensemble] re-weighted strategy wins this pass")

            key = key_of(cand)
            if key <= best_key:                 # lexicographic improvement
                best_key, best_state = key, cand
                cur = cand
            else:                               # do not drift away from the best
                cur = best_state

            n_pen_iter = it + 1
            if verbose:
                nv = int(np.sum(v > 1e-9))
                _, vb = viol_at(best_state[0], best_state[1])
                print(f"  [ensemble] constraint pass {n_pen_iter}: "
                      f"{nv} frequency(ies) outside "
                      f"[{lo_r if lo_r is not None else '-inf'}, "
                      f"{hi_r if hi_r is not None else '+inf'}], "
                      f"max violation {100.0 * float(v.max()):.2f}% "
                      f"(best kept: {100.0 * float(vb.max()):.2f}%)")

        sel_arr, s_arr, F = best_state
        q, v = viol_at(sel_arr, s_arr)
        max_viol = float(v.max())
        feasible = max_viol <= 1e-4
        if verbose:
            print(f"  [ensemble] code check {lo_r if lo_r is not None else '-inf'}"
                  f" ≤ mean/target ≤ {hi_r if hi_r is not None else '+inf'}: "
                  f"{'✓ satisfied' if feasible else '⚠ NOT satisfied'} "
                  f"(max violation {100.0 * max_viol:.2f}%)")

    k = len(sel_arr)

    # ---- outputs ------------------------------------------------------
    scaled = Sv[sel_arr] * s_arr[:, None]
    mean_v = scaled.mean(axis=0)
    ratio = mean_v / Tv
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma_v = np.std(np.log(np.where(scaled > 0, scaled, np.nan)),
                         axis=0, ddof=1) if k > 1 else np.zeros(idx.size)

    mean_full = np.full(m, np.nan)
    ratio_full = np.full(m, np.nan)
    sigma_full = np.full(m, np.nan)
    mean_full[idx] = mean_v
    ratio_full[idx] = ratio
    sigma_full[idx] = sigma_v

    return {
        "indices": [int(x) for x in sel_arr],
        "scales": s_arr,
        "mspe_pct": 100.0 * F,
        "mspe_greedy_pct": 100.0 * F_greedy,
        "exhaustive": bool(max_enumerate > 0 and n_select <= 12
                           and 0 < n_combos <= max_enumerate),
        "n_swap": n_swap,
        "n_candidates": n,
        "n_select": k,
        "feasible": bool(feasible),
        "max_violation_pct": 100.0 * max_viol,
        "penalty_iterations": int(n_pen_iter),
        "mean_lower": lo_r,
        "mean_upper": hi_r,
        "mean_spectrum": mean_full,
        "ratio": ratio_full,
        "sigma_ln": sigma_full,
    }


# ---------------------------------------------------------------------------
# Diagnostics & reporting
# ---------------------------------------------------------------------------

def ensemble_diagnostics(spectra, freqs, target, scales, weights=None,
                         valid_mask=None, tol=0.10,
                         mean_lower=None, mean_upper=None):
    """Verify a given ensemble (selection + scales) against the target.

    Parameters
    ----------
    spectra : ndarray (n_selected, m) — the selected spectra (unscaled)
    freqs : ndarray (m,) — frequency grid (Hz)
    target : ndarray (m,) — target spectrum
    scales : sequence of float — scale factor actually applied to each spectrum
    tol : float — tolerance band around mean/target = 1 used for the check
    mean_lower, mean_upper : float, optional — hard bounds on mean/target
        (ASCE/EC8 style); when given, the residual violation is reported too.

    Returns
    -------
    dict with the ensemble mean, mean/target ratios, ln-dispersion, weighted
    MSPE (%), per-frequency table and summary statistics.
    """
    S = np.asarray(spectra, dtype=float)
    T = np.asarray(target, dtype=float).ravel()
    f = np.asarray(freqs, dtype=float).ravel()
    s = np.asarray(scales, dtype=float).ravel()
    if S.ndim != 2 or S.shape[1] != T.size:
        raise ValueError("spectra and target are not on the same frequency grid")
    if s.size != S.shape[0]:
        raise ValueError("one scale factor per spectrum is required")

    if valid_mask is None:
        valid_mask = T > 0
    valid_mask = np.asarray(valid_mask, dtype=bool).ravel()
    w = _normalise(None if weights is None else np.asarray(weights)[valid_mask],
                   int(valid_mask.sum()))

    scaled = S * s[:, None]
    mean = scaled.mean(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(T > 0, mean / np.where(T > 0, T, 1.0), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            ln = np.log(np.where(scaled > 0, scaled, np.nan))
        sigma = np.nanstd(ln, axis=0, ddof=1) if s.size > 1 else np.zeros(T.size)

    rel = (mean[valid_mask] - T[valid_mask]) / T[valid_mask]
    mspe = float(np.sum(w * rel * rel) * 100.0)
    abs_dev = np.abs(rel)
    mean_abs = float(np.mean(abs_dev) * 100.0) if abs_dev.size else float("nan")
    rms = float(np.sqrt(np.mean(rel * rel)) * 100.0) if rel.size else float("nan")

    below = np.flatnonzero((ratio[valid_mask] < 1.0 - tol))
    above = np.flatnonzero((ratio[valid_mask] > 1.0 + tol))

    # ---- optional hard code check (ASCE/EC8 style) --------------------
    rv = ratio[valid_mask]
    viol_lo = (np.maximum(0.0, float(mean_lower) - rv)
               if mean_lower is not None else np.zeros(rv.size))
    viol_hi = (np.maximum(0.0, rv - float(mean_upper))
               if mean_upper is not None else np.zeros(rv.size))
    viol = np.maximum(viol_lo, viol_hi)
    max_viol = float(viol.max()) if viol.size else 0.0
    checked = (mean_lower is not None) or (mean_upper is not None)

    return {
        "freqs": f,
        "target": T,
        "scales": s,
        "scaled": scaled,
        "mean": mean,
        "ratio": ratio,
        "sigma_ln": sigma,
        "mspe_pct": mspe,
        "mean_abs_dev_pct": mean_abs,
        "rms_dev_pct": rms,
        "max_abs_dev_pct": float(np.max(abs_dev) * 100.0) if abs_dev.size else np.nan,
        "worst_freq_hz": float(f[valid_mask][int(np.argmax(abs_dev))]) if abs_dev.size else np.nan,
        "max_sigma_ln": float(np.nanmax(sigma[valid_mask])) if np.any(valid_mask) else np.nan,
        "n_below": int(below.size),
        "n_above": int(above.size),
        "tol": float(tol),
        "valid_mask": valid_mask,
        "n_spectra": int(s.size),
        "mean_lower": mean_lower,
        "mean_upper": mean_upper,
        "code_checked": bool(checked),
        "max_violation_pct": 100.0 * max_viol,
        "code_ok": bool(checked and max_viol <= 1e-4),
        "n_violating": int(np.sum(viol > 1e-4)),
    }


def format_ensemble_report(diag, records=None, title="", s_min=None, s_max=None,
                           max_sigma=None, width=78):
    """Build the text report of the ensemble check.

    Parameters
    ----------
    diag : dict — output of :func:`ensemble_diagnostics`
    records : list of dict, optional — one dict per selected spectrum; keys used
        when present: ``station``, ``event_name``, ``magnitude``, ``distance``,
        ``vs30_val``, ``scale``/``ens_scale``, ``mspe_amp``.
    title : str — heading
    s_min, s_max : float, optional — scale bounds used by the optimiser
    max_sigma : float, optional — dispersion limit to flag against
    """
    L = []
    bar = "=" * width
    L.append(bar)
    L.append("  ENSEMBLE (MEAN SPECTRUM) SELECTION REPORT")
    if title:
        L.append(f"  {title}")
    L.append(bar)
    L.append("")
    L.append("─── Ensemble ───")
    L.append(f"  Spectra in the set:        {diag['n_spectra']}")
    if s_min is not None and s_max is not None:
        L.append(f"  Scale-factor range:        [{s_min:g}, {s_max:g}]")
    L.append(f"  Weighted MSPE of the mean: {diag['mspe_pct']:.4f} %")
    L.append(f"  Average |mean/target − 1|: {diag.get('mean_abs_dev_pct', float('nan')):.2f} %"
             f"  (RMS {diag.get('rms_dev_pct', float('nan')):.2f} %)")
    L.append(f"  Max |mean/target − 1|:     {diag['max_abs_dev_pct']:.2f} % "
             f"(at {diag['worst_freq_hz']:.3g} Hz)")
    L.append(f"  Frequencies below 1−{diag['tol']:.0%}:      {diag['n_below']}")
    L.append(f"  Frequencies above 1+{diag['tol']:.0%}:      {diag['n_above']}")
    L.append(f"  Max σ_ln (dispersion):     {diag['max_sigma_ln']:.3f}")
    if max_sigma is not None:
        ok = diag["max_sigma_ln"] <= max_sigma
        L.append(f"  σ_ln limit {max_sigma:.2f}:          "
                 f"{'✓ satisfied' if ok else '⚠ EXCEEDED'}")
    if diag.get("code_checked"):
        lo = diag.get("mean_lower")
        hi = diag.get("mean_upper")
        band = (f"[{lo:g}, {hi:g}]" if lo is not None and hi is not None
                else (f"≥ {lo:g}" if lo is not None else f"≤ {hi:g}"))
        L.append(f"  Code check mean/target {band}:"
                 f"    {'✓ satisfied' if diag.get('code_ok') else '⚠ VIOLATED'}"
                 f"  (max violation {diag.get('max_violation_pct', 0.0):.2f} %, "
                 f"{diag.get('n_violating', 0)} frequency(ies) outside)")
    L.append("")

    if records:
        L.append("─── Selected spectra (scale factors actually applied) ───")
        L.append(f"{'#':>3}  {'Station':<13}{'Event':<24}{'M':>5}{'R_km':>7}"
                 f"{'Vs30':>7}{'s':>7}{'MSPE%':>9}")
        L.append("-" * width)
        for i, r in enumerate(records, start=1):
            sc = r.get("ens_scale", r.get("scale", 1.0))
            L.append(f"{i:>3}  {str(r.get('station', '?'))[:12]:<13}"
                     f"{str(r.get('event_name', ''))[:23]:<24}"
                     f"{float(r.get('magnitude', 0) or 0):>5.1f}"
                     f"{float(r.get('distance', 0) or 0):>7.1f}"
                     f"{float(r.get('vs30_val', 0) or 0):>7.0f}"
                     f"{float(sc):>7.3f}"
                     f"{float(r.get('mspe_amp', float('nan'))):>9.2f}")
        L.append("")

    L.append("─── Mean / target by frequency ───")
    L.append(f"{'f [Hz]':>9}{'T [s]':>9}{'Target':>12}{'Mean':>12}"
             f"{'Mean/T':>9}{'σ_ln':>8}")
    L.append("-" * width)
    for k in np.flatnonzero(diag["valid_mask"]):
        fk = diag["freqs"][k]
        L.append(f"{fk:>9.3f}{(1.0 / fk if fk > 0 else np.nan):>9.3f}"
                 f"{diag['target'][k]:>12.4e}{diag['mean'][k]:>12.4e}"
                 f"{diag['ratio'][k]:>9.3f}{diag['sigma_ln'][k]:>8.3f}")
    L.append(bar)
    return L


# ---------------------------------------------------------------------------
# Plotting (optional — matplotlib)
# ---------------------------------------------------------------------------

def plot_ensemble_mean(freqs, target, spectra, scales, path, title="",
                       valid_mask=None, sigma_band=True, dpi=150,
                       mean_lower=None, mean_upper=None, stats=None,
                       extra_lines=None):
    """Save a figure: target, scaled individual spectra, ensemble mean ±σ band.

    ``mean_lower`` / ``mean_upper`` (optional) shade the admissible band of the
    ASCE/EC8-style code check.

    ``stats`` (optional) is the dict returned by :func:`ensemble_diagnostics`.
    It is written on the figure as a box with the distance of the ensemble mean
    to the target (average / max / weighted), the dispersion and the verdict of
    the code check.  When the band cannot be met the box states that the
    plotted set is the best solution among those tested.

    ``extra_lines`` (optional) are additional free-text lines for that box, e.g.
    the traced range of the per-record scale factors.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:            # pragma: no cover
        print(f"  ⚠ matplotlib unavailable ({exc}) — skipping ensemble figure")
        return None

    f = np.asarray(freqs, dtype=float)
    T = np.asarray(target, dtype=float)
    S = np.asarray(spectra, dtype=float)
    s = np.asarray(scales, dtype=float)
    scaled = S * s[:, None]
    mean = scaled.mean(axis=0)
    sigma = np.nanstd(np.log(np.where(scaled > 0, scaled, np.nan)), axis=0, ddof=1) \
        if s.size > 1 else np.zeros_like(mean)

    fig, ax = plt.subplots(figsize=(10, 6))
    if mean_lower is not None or mean_upper is not None:
        lo_b = T * (float(mean_lower) if mean_lower is not None else 0.0)
        hi_b = T * (float(mean_upper) if mean_upper is not None
                    else float(np.nanmax(mean) * 10.0))
        ax.fill_between(f, lo_b, hi_b, color="#22c55e", alpha=0.10,
                        label="admissible mean band", zorder=1)
        ax.loglog(f, lo_b, ":", color="#16a34a", lw=1.0, rasterized=True,
                  zorder=4)
        if mean_upper is not None:
            ax.loglog(f, hi_b, ":", color="#16a34a", lw=1.0,
                      rasterized=True, zorder=4)
    for row in scaled:
        ax.loglog(f, row, color="#9ca3af", lw=0.7, alpha=0.55,
                  rasterized=True, zorder=2)
    ax.loglog(f, target, "k-", lw=2.6, label="Target spectrum", zorder=5)
    ax.loglog(f, mean, "-", color="#dc2626", lw=2.2,
              label=f"Ensemble mean ({s.size} spectra)", zorder=6)
    if sigma_band and np.any(np.isfinite(sigma)):
        lo = mean * np.exp(-sigma)
        hi = mean * np.exp(+sigma)
        ax.fill_between(f, lo, hi, color="#dc2626", alpha=0.15,
                        label="mean ± σ$_{ln}$", zorder=3)
    ax.axhline(0, color="none")
    ax.set_xlabel("Frequency [Hz]")
    ax.set_ylabel("S$_a$ [g]")
    ax.set_title(title or "Ensemble mean vs target")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="upper left", framealpha=0.85)

    # ---- annotation: how far the ensemble MEAN sits from the target -----
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(T > 0, mean / np.where(T > 0, T, 1.0) - 1.0, np.nan)
    ok = np.isfinite(rel)

    txt = [f"N = {s.size} RotD50 spectra"]
    if stats:
        txt.append(f"weighted MSPE of mean = {stats.get('mspe_pct', np.nan):6.3f} %")
        txt.append(f"average |mean/T-1|  = {stats.get('mean_abs_dev_pct', np.nan):6.2f} %"
                   f"   <- average target distance")
        txt.append(f"max |mean/T-1|      = {stats.get('max_abs_dev_pct', np.nan):6.2f} %"
                   f"   @ {stats.get('worst_freq_hz', float('nan')):.3g} Hz")
        txt.append(f"max sigma_ln        = {stats.get('max_sigma_ln', np.nan):6.2f}")
        if extra_lines:
            txt.extend(str(x) for x in extra_lines)
        else:
            txt.append(f"scale factor        = {s.min():.3f} – {s.max():.3f}")
    elif np.any(ok):
        txt.append(f"average |mean/T-1|  = {100.0 * np.mean(np.abs(rel[ok])):6.2f} %"
                   f"   <- average target distance")
        txt.append(f"max |mean/T-1|      = {100.0 * np.max(np.abs(rel[ok])):6.2f} %")
        if extra_lines:
            txt.extend(str(x) for x in extra_lines)

    if mean_lower is not None or mean_upper is not None:
        band = (f"[{mean_lower:g}, {mean_upper:g}]"
                if mean_lower is not None and mean_upper is not None
                else (f">= {mean_lower:g}" if mean_lower is not None
                      else f"<= {mean_upper:g}"))
        ok_code = None if not stats else stats.get("code_ok")
        if ok_code is None and np.any(ok):
            lo_v = -np.inf if mean_lower is None else float(mean_lower)
            hi_v = np.inf if mean_upper is None else float(mean_upper)
            ratio_ok = rel[ok] + 1.0
            ok_code = bool(np.all((ratio_ok >= lo_v) & (ratio_ok <= hi_v)))
        if ok_code:
            txt.append(f"ASCE/EC8 band {band}: SATISFIED")
        else:
            res = None if not stats else stats.get("max_violation_pct")
            extra = (f" (residual {res:.2f} %)"
                     if res is not None and np.isfinite(res) else "")
            txt.append(f"ASCE/EC8 band {band}: NOT SATISFIED{extra}")
            txt.append("-> best solution among those tested")

    ax.text(0.985, 0.015, "\n".join(txt), transform=ax.transAxes,
            fontsize=7.5, family="monospace", ha="right", va="bottom",
            bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                      edgecolor="#64748b", alpha=0.9), zorder=10)

    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Self-test (synthetic; no database needed)
# ---------------------------------------------------------------------------

def _self_test():
    rng = np.random.default_rng(7)
    m = 40
    f = np.logspace(np.log10(0.5), np.log10(33.0), m)
    f0, f1 = 1.0, 0.15
    T = 0.05 + 0.6 * (f / 33.0) ** -0.9
    n = 120
    base = T[None, :] * np.exp(rng.normal(0.0, 0.35, size=(n, m)))
    base *= np.exp(rng.normal(0.0, 0.25, size=(n, 1)))
    res = select_ensemble(base, T, 15, s_min=1.0, s_max=2.0, verbose=True)
    print(f"\n  MSPE(mean) = {res['mspe_pct']:.3f}%  "
          f"scales ∈ [{res['scales'].min():.3f}, {res['scales'].max():.3f}]")
    d = ensemble_diagnostics(base[res["indices"]], f, T, res["scales"])
    print("\n".join(format_ensemble_report(d, title="self-test",
                                           s_min=1.0, s_max=2.0)[:12]))


if __name__ == "__main__":
    _self_test()
