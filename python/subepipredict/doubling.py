"""Successive first-passage times for doublings of cumulative incidence."""

from __future__ import annotations

import numpy as np


def getDoublingTimeCurve(curve, DT, print1=0):
    """Return crossing rows, initial count, daily cumulative curve and successive durations.

    Time starts at the first observation and successive observations are DT units
    apart. For a positive initial count C0, find the first time the linearly
    interpolated cumulative count reaches 2*C0, 4*C0, etc. Return at most 30
    durations. A nonpositive initial count has no defined relative doubling.
    As in the MATLAB interface, the daily cumulative curve is empty if there
    is no doubling, and the initial count is None for a series of length <= 1.
    """
    curve = np.asarray(curve, dtype=float).ravel()
    curve2 = np.empty((0, 2))
    if curve.size <= 1:
        return np.empty((0, 2)), None, curve2, np.empty(0)

    cumulative = np.cumsum(curve)
    times = np.arange(curve.size) * DT
    initial = float(cumulative[0])
    crossings = [(0.0, initial)]
    target = initial
    if initial > 0:
        for _ in range(30):
            target *= 2
            if not np.isfinite(target):
                break
            hits = np.flatnonzero(cumulative >= target)
            if not hits.size:
                break
            right = hits[0]
            left = right - 1
            fraction = (target - cumulative[left]) / (cumulative[right] - cumulative[left])
            crossings.append((times[left] + fraction * DT, target))

    tds = np.asarray(crossings)
    durations = np.diff(tds[:, 0])
    if durations.size:
        days = np.arange(np.floor(times[-1]) + 1)
        curve2 = np.column_stack((days, np.interp(days, times, cumulative)))

    if print1:
        import matplotlib.pyplot as plt

        plt.subplot(1, 2, 1)
        plt.plot(times, cumulative, "-")
        plt.xlabel("Time", fontsize=16)
        plt.ylabel("Cumulative cases", fontsize=16)
        plt.subplot(1, 2, 2)
        plt.plot(tds[:, 1], np.r_[0, durations], "ro--")
        plt.ylabel("Doubling time", fontsize=16)
        plt.xlabel("Doubling cumulative incidence", fontsize=16)

    return tds, initial, curve2, durations
