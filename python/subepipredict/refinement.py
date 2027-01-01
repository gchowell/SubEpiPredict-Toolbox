"""Bounded, per-component-count refinement of the original onset threshold grid.

A successful search replaces only its parent. All coarse diagnostics still
describe the original sweep. Failed and partially active trials can delimit
a bracket but can never supply parameters or displace a valid fit.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .aicc import getAICc, subepidemicAICcAdjustment
from .errors import SubEpiPredictError
from .model import simulateSubepidemic, unpackSubepidemicParameters
from .search import subepidemicOrderLabels, subepidemicSearchSpace, unique_rows_stable


PROFILE_COLUMNS = ["nCandidate", "parentThreshold", "round", "onset_thr", "AICc",
                   "lastOnset", "success", "nActive", "selected"]
SUMMARY_COLUMNS = ["nCandidate", "parentThreshold", "threshold", "coarseAICc", "AICc", "rounds", "stopCode"]


@dataclass
class _Point:
    threshold: float
    score: float = math.nan
    params: np.ndarray | None = None
    terms: tuple | None = None
    onset: float = math.nan
    success: bool = False
    active: float = math.nan

    @property
    def valid(self):
        return self.params is not None and math.isfinite(self.score)


def _minima(scores, limit):
    """Indices in threshold order. A plateau is represented by its left edge."""
    padded = np.r_[np.inf, scores, np.inf]
    ids = np.flatnonzero(np.isfinite(scores) & (scores < padded[:-2]) & (scores <= padded[2:]))
    return ids[np.argsort(scores[ids], kind="stable")[:limit]]


def _midpoint(lo, hi, cutoff):
    """Thresholds at or below cutoff have the same onset as zero."""
    mid = lo + (hi - lo) / 2
    if mid <= cutoff:
        mid = cutoff + (hi - cutoff) / 2
    return mid if lo < mid < hi and mid > cutoff else None


def _refine_bracket(n, left, center, right, cutoff, settings, evaluate):
    """Use up to two new evaluations per round. Never move on a tie."""
    parent = center

    def record(point, level):
        return [n, parent.threshold, level, point.threshold, point.score, point.onset,
                float(point.success), point.active, 0.]

    rows = [record(parent, 0)]
    selected = 0
    stop = 2  # round limit
    for level in range(1, settings.refineMaxRounds + 1):
        proposed = [_midpoint(left.threshold, center.threshold, cutoff),
                    _midpoint(center.threshold, right.threshold, cutoff)]
        if all(q is None for q in proposed):
            stop = 3  # exhausted at floating point precision
            break
        warm = [p.params for p in (center, left, right) if p.valid]
        trials = []
        best = center
        for q in proposed:
            if q is None:
                continue
            point = evaluate(q, warm)
            rows.append(record(point, level))
            trials.append(point)
            if point.valid and point.score < best.score:
                best = point
                selected = len(rows) - 1

        stable = (center.score - best.score <= settings.refineAICcTol and
                  all(p.valid and abs(p.onset - center.onset) <= settings.refineOnsetTol
                      for p in trials))
        ordered = sorted([left, center, right] + trials, key=lambda p: p.threshold)
        i = next(i for i, p in enumerate(ordered) if p is best)
        left, center, right = ordered[i - 1:i + 2]
        if stable:
            stop = 1  # small improvement AND stable last onset
            break
    rows[selected][-1] = 1.
    summary = [n, parent.threshold, center.threshold, parent.score, center.score, rows[-1][2], stop]
    return center, rows, summary


def refine_screen(ranks, params, terms, diagnostics, upper, context, data, dist, settings, solver, rng):
    """Update the unsorted working arrays in place, keeping the coarse grid immutable."""
    profile, summary = [], []
    probes = settings.copy()
    probes.fitMaxAttempts = 1  # no fallback random starts, preserve the bootstrap stream
    anchor = context.I0
    y = context.ydata
    flag = context.flag1
    method = context.method1
    adjust = subepidemicAICcAdjustment(method, y, anchor)[0]
    for count in np.unique(ranks[:, 0]):
        n = int(count)
        if n < 2:
            continue
        cutoff = anchor if n == 2 else min(anchor, 1.)
        thresholds = np.unique(diagnostics[diagnostics[:, 0] == n, 1])
        thresholds = thresholds[np.isfinite(thresholds) & ((thresholds == 0) | (thresholds > cutoff))]
        lookup = {ranks[i, 1]: i for i in np.flatnonzero(ranks[:, 0] == n)}
        scores = np.array([ranks[lookup[q], 2] if q in lookup else np.inf for q in thresholds])
        minima = _minima(scores, settings.refineMaxMinima)
        lb, ub, is_log, z0 = subepidemicSearchSpace(n, data, flag, method, probes)
        dim = 4 * n + 2
        ctx = context.copy()
        ctx.npatches = n

        def onset(q, p):
            blocks = unpackSubepidemicParameters(p, n)[:4]
            activation = simulateSubepidemic(ctx.timevect, anchor, n, 0, q, flag, *blocks, ctx.odeOptions)[-1]
            if not np.all(activation.active):
                raise SubEpiPredictError(
                    "SubEpiPredict:RefinementParentMismatch",
                    "Could not reconstruct the fully active %d-component fit at %g." % (n, q),
                )
            return float(np.max(activation.time))

        def evaluate(q, warm):
            ctx.onset_thr = q
            starts, _ = unique_rows_stable(np.vstack(warm + [z0]))
            p, value, info = solver(ctx, z0, lb, ub, is_log, starts, 0, probes, rng)
            if not info.success:
                return _Point(q)
            if info.nActive != n:
                return _Point(q, success=True, active=info.nActive)
            score, fit, penalty, *_ = getAICc(method, dist, n, flag, 1, value, y.size, 0, adjust, ub > lb)
            if not math.isfinite(score):
                return _Point(q, success=True, active=n)
            p, _, _ = subepidemicOrderLabels(p, n, 0, q, anchor, lb, ub)
            return _Point(q, score, p, (fit, penalty), onset(q, p), True, n)

        # A failed fit remains a geometric boundary. Never jump over one.
        grid = []
        for q, score in zip(thresholds, scores):
            if not math.isfinite(score):
                grid.append(_Point(q))
            else:
                row = lookup[q]
                grid.append(_Point(q, score, params[row, :dim].copy(), tuple(terms[row]), success=True, active=n))
        for j in minima:
            center = grid[j]
            center.onset = onset(center.threshold, center.params)
            left = grid[j - 1] if j else _Point(0.)
            right = grid[j + 1] if j + 1 < len(grid) else _Point(max(upper, center.threshold))
            winner, trace, result = _refine_bracket(n, left, center, right, cutoff, probes, evaluate)
            profile.extend(trace)
            summary.append(result)
            if winner is not center:
                i = lookup[center.threshold]
                ranks[i, 1:] = winner.threshold, winner.score
                params[i, :dim] = winner.params
                terms[i] = winner.terms

    return (np.asarray(profile, dtype=float).reshape(-1, len(PROFILE_COLUMNS)),
            np.asarray(summary, dtype=float).reshape(-1, len(SUMMARY_COLUMNS)))
