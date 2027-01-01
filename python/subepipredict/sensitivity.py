"""Plot a single local AICc profile against threshold and onset time."""

from __future__ import annotations

import csv
import os
from collections.abc import Mapping
from numbers import Real
from pathlib import Path

import numpy as np

from .errors import SubEpiPredictError, subepidemicWarning
from .refinement import PROFILE_COLUMNS


def _read_profile(source, input_dir):
    """Read just the trace, even when the ABC file also stores optimizer objects."""
    if isinstance(source, (str, os.PathLike)):
        from scipy.io import loadmat

        path = Path(source)
        csv_source = path.suffix.lower() == ".csv"
        if csv_source:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                reader = csv.reader(stream)
                if next(reader, None) != PROFILE_COLUMNS:
                    raise ValueError("Expected a refinementProfile CSV with the nine standard columns.")
                source = list(reader)
            suffix = "-refinementProfile.csv"
            if not path.name.endswith(suffix):
                return _read_profile(source, input_dir)
            path = path.with_name(path.name[:-len(suffix)] + ".mat")
        # User-supplied matrices and standalone profiles have no fit identity.
        # A driver-generated ABC file and its CSV must agree with the run.
        if not csv_source or path.is_file():
            saved = loadmat(path, variable_names=["refinementProfile", "fitRunId"])
            if np.size(saved.get("fitRunId", [])):
                from ._fit_records import verified_screen

                verified_screen(path, input_dir, saved["fitRunId"].item())
                if csv_source:
                    observed = _read_profile(source, input_dir)
                    expected = _read_profile(saved, input_dir)
                    if observed.shape != expected.shape or not np.allclose(
                            observed, expected, rtol=1e-13, atol=0.0, equal_nan=True):
                        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Profile CSV disagrees with its ABC file.")
            if not csv_source:
                source = saved
    if isinstance(source, Mapping):
        if "refinementProfile" not in source:
            raise ValueError("Missing refinementProfile. Pass the ABC file or fit.screen.")
        source = source["refinementProfile"]
    if np.iscomplexobj(source):
        raise ValueError("Expected a real refinementProfile matrix.")
    profile = np.asarray(source, dtype=float)
    if profile.shape in ((0,), (0, 0)):
        return np.empty((0, len(PROFILE_COLUMNS)))
    if profile.ndim != 2 or profile.shape[1] != len(PROFILE_COLUMNS):
        raise ValueError("Expected a refinementProfile matrix with nine columns.")
    return profile


def _local_rows(source, nCandidate, parentThreshold, input_dir="./input"):
    """Use the recorded choice. Failed and partly active trials never enter a panel."""
    for value, name in ((nCandidate, "nCandidate"), (parentThreshold, "parentThreshold")):
        if value is not None and (isinstance(value, bool) or not isinstance(value, Real)
                                  or not np.isfinite(value) or value < 0):
            raise ValueError(f"{name} must be a finite nonnegative number.")
    if nCandidate is not None and (nCandidate < 2 or nCandidate != int(nCandidate)):
        raise ValueError("nCandidate must be an integer of at least 2.")
    profile = _read_profile(source, input_dir)
    if not len(profile):
        return profile, True
    valid = (np.isfinite(profile).all(axis=1) & (profile[:, 0] >= 2)
             & (profile[:, 6] == 1) & (profile[:, 7] == profile[:, 0]))
    match = valid & (profile[:, 8] == 1)
    if nCandidate is not None:
        match &= profile[:, 0] == nCandidate
    if parentThreshold is not None:
        q = profile[:, 1]
        exact = q == parentThreshold
        if np.any(match & exact):
            match &= exact
        else:
            # Python CSV export rounds to 15 significant digits.
            match &= np.abs(q - parentThreshold) <= 1e-13 * np.maximum(np.abs(q), abs(parentThreshold))
    winners = profile[match]
    if not len(winners):
        raise ValueError("No fully active selected fit matches this component count and parent threshold.")
    best = winners[np.lexsort((winners[:, 1], winners[:, 0], winners[:, 4]))[0]]
    group = (profile[:, 0] == best[0]) & (profile[:, 1] == best[1])
    rows = profile[group & valid]
    coarse = rows[rows[:, 2] == 0]
    if (len(coarse) != 1 or coarse[0, 3] != best[1] or np.sum(rows[:, 8] == 1) != 1
            or best[4] != np.min(rows[:, 4])):
        raise ValueError("Each profile must have one coarse parent and one selected minimum.")
    return rows, len(rows) == np.sum(group)


def _draw(fig, rows, complete):
    navy, teal, orange, muted = "#18344B", "#087E83", "#D5522E", "#566F80"
    count = int(rows[0, 0])
    parent = np.flatnonzero(rows[:, 2] == 0)[0]
    chosen = np.flatnonzero(rows[:, 8] == 1)[0]
    order = np.argsort(rows[:, 3], kind="stable")
    delta = rows[:, 4] - rows[chosen, 4]
    ymax = max(2., delta.max())
    axes = fig.subplots(1, 2, sharey=True)
    fig.subplots_adjust(left=.076, right=.973, bottom=.235, top=.763, wspace=.16)
    fig.suptitle(f"Local AICc sensitivity for {count} sub-epidemics", x=.076, y=.95, ha="left",
                 fontsize=18, weight="bold", color=navy)
    onset = "Second onset" if count == 2 else "Last onset"
    for ax, col, label in zip(axes, [3, 5], ["Onset threshold", onset + " (observation intervals)"]):
        x = rows[:, col]
        margin = .07 * np.ptp(x) or max(.5, .05 * abs(x[0]))
        ax.set(xlim=(x.min() - margin, x.max() + margin), ylim=(-.075 * ymax, 1.1 * ymax),
               facecolor="white")
        ax.set_xlabel(label, fontsize=11, weight="bold", color=navy, labelpad=9)
        ax.tick_params(colors=navy, labelsize=10, length=3)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DDE7EB", linewidth=.8)
        ax.grid(axis="x", visible=False)
        for side, spine in ax.spines.items():
            spine.set_visible(side in ("left", "bottom"))
            spine.set_color("#AABCC5")
        ref = ax.axhline(2, ls=(0, (5, 4)), lw=1.1, color=muted, label="ΔAICc = 2")
        # Missing trials and reversals in onset order preclude a connecting line.
        dx = np.diff(x[order])
        if len(x) > 1 and complete and (np.all(dx > 0) or np.all(dx < 0)):
            ax.plot(x[order], delta[order], color="#7DBCBD", lw=1.5)
        dots, = ax.plot(x, delta, "o", color=teal, ms=6.5, mec="white", mew=.7, label="Evaluated fit")
        first, = ax.plot(x[parent], delta[parent], "s", ms=12, mfc="white", mec=navy, mew=1.8,
                         label="Coarse parent")
        best, = ax.plot(x[chosen], delta[chosen], "D", ms=8.5, mfc=orange, mec="white", mew=.8,
                        label="Selected fit")
        for start, name, idx, color in ((0., "Coarse", parent, navy), (.51, "Selected", chosen, orange)):
            ax.text(start, 1.088, f"{name}   {x[idx]:.6g}", fontsize=11.5, weight="bold",
                    color=color, transform=ax.transAxes)
    axes[0].set_ylabel("ΔAICc", fontsize=12, color=navy, labelpad=10)
    fig.legend(handles=[dots, first, best, ref], ncol=4, loc="lower center",
               bbox_to_anchor=(.52, .02), frameon=False, fontsize=10.5, labelcolor=navy)


def plotThresholdSensitivity(source, nCandidate=None, parentThreshold=None, *, input_dir="./input"):
    """Return a two-panel Matplotlib figure, or None for an empty adaptive profile.

    Pass fit.screen, an ABC MAT file, a refinementProfile CSV file or the
    nine-column matrix. Set input_dir for driver files fitted on custom data.
    By default the lowest-scoring local winner determines
    the bracket. Optionally select a component count and a coarse parent
    threshold. The AICc reference is that bracket's winner. The line at 2 is
    a visual guide and does not define a confidence interval.

    Example: fig = plotThresholdSensitivity(fit.screen, nCandidate=2)
    """
    rows, complete = _local_rows(source, nCandidate, parentThreshold, input_dir)
    if not len(rows):
        return None
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(12, 5.5), facecolor="white")
    try:
        _draw(fig, rows, complete)
    except Exception:
        plt.close(fig)
        raise
    return fig


def write_threshold_sensitivity(stem, profile, enabled):
    """Write a fresh companion without a GUI or changes to the current figure."""
    path = Path(str(stem) + "-thresholdSensitivity.png")
    try:
        # A fresh ABC file supersedes its previous automatically generated image.
        if path.is_file():
            path.unlink()
        if not enabled or not len(profile):
            return None
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        rows, complete = _local_rows(profile, None, None)
        fig = Figure(figsize=(12, 5.5), facecolor="white")
        FigureCanvasAgg(fig)
        _draw(fig, rows, complete)
        fig.savefig(path, dpi=160, facecolor="white")
        return str(path)
    except Exception as exc:
        # A missing graphics dependency must not interrupt ranking or bootstrapping.
        subepidemicWarning("SubEpiPredict:SensitivityExport", "Could not export %s (%s).", path, exc)
        return None
