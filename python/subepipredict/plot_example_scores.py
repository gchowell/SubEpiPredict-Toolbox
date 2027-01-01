"""Draw the four-day forecast and score comparison from an m13 figure folder.

Use the Python images folder or MATLAB's F.folder. Complete exports must
include four ranks and all four rules. This script never fits a model.
"""
import argparse
import csv
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np


def read_report(folder, output=None):
    path = folder / "ensemble_scores_4day.csv"
    with path.open(encoding="utf-8-sig", newline="") as stream:
        scores = list(csv.DictReader(stream))
    py = (folder / "README_figures_info.json").exists()
    meta = json.loads((folder / ("README_figures_info.json" if py else "manifest.json")).read_text())
    run_id = meta["fitRunId"]
    if py:
        runs = (output or folder.parent) / "runs" / run_id
    else:
        runs = folder.parent
    grid = np.full((4, 3), np.nan)
    observed = None
    for i, code in enumerate((-1, 1, 2, 3)):
        rows = [r for r in scores if r["Status"] == "Scored" and int(r["WeightCode"]) == code]
        if len(rows) != 3 or {int(r["Members"]) for r in rows} != {2, 3, 4}:
            raise ValueError("Four ranks and all 12 scored ensembles are required.")
        archive = rows[0]["ForecastArchive"]
        if any(r["ForecastArchive"] != archive for r in rows) or Path(archive).name != archive:
            raise ValueError("Expected one archived forecast per rule.")
        directory = runs / archive
        details = json.loads((directory / "manifest.json").read_text())
        if (details["fitRunId"], details["horizon"], details["weight_type1"], details["scored"],
                details["origin"], details["area"]) != (run_id, 4, code, True, "05-11-2020", 52):
            raise ValueError("The report does not match this four-day forecast.")
        table, = directory.glob("performance-forecasting-byHorizon-*.csv")
        values = np.loadtxt(table, delimiter=",", skiprows=1)
        last = values[values[:, 1] == 4]
        baseline = last[last[:, 0] == 0][0]
        for row in rows:
            size = int(row["Members"])
            value = float(row["RelativeWIS"])
            saved = last[last[:, 0] == 100 + size][0]
            if not np.isclose(value, saved[5] / baseline[5]):
                raise ValueError("Recalculated relative WIS differs from the comparison CSV.")
            grid[i, size - 2] = value
        if code == -1:
            trajectory, = directory.glob("Ensemble(4)-*.csv")
            curve = np.genfromtxt(trajectory, delimiter=",", names=True)
            targets = curve[-4:]
            observed = targets["data"]
            level = np.mean(curve["data"][-11:-4])
            if not np.array_equal(observed, [1589, 1735, 1773, 1665]) or not np.isclose(
                    np.mean(abs(observed - level)), 63.5):
                raise ValueError("Unexpected U.S. observations or baseline.")
    if not np.isfinite(grid).all():
        raise ValueError("Incomplete scores.")
    return targets, level, grid, ("Python" if py else "MATLAB")


def draw(folder, output=None, destination=None):
    target, level, grid, source = read_report(folder, output)
    if destination is None:
        destination = folder if source == "Python" else folder.parent / (folder.name + "-comparison")
    destination.mkdir(parents=True, exist_ok=True)
    ink, grey, blue, orange = "#132D43", "#486071", "#006F78", "#B55421"
    fig = plt.figure(figsize=(13, 6.15), facecolor="white")
    def label(x, y, s, size, color=ink, weight="normal", ha="left"):
        return fig.text(x, y, s, color=color, size=size, fontweight=weight, ha=ha, va="center")

    label(.047, .935, "SUBEPIPREDICT    /    U.S. DAILY COVID-19 DEATHS", 10, blue, "bold")
    label(.954, .935, f"{source}   ·   m13   ·   May 11, 2020 origin", 10, grey, ha="right")
    label(.046, .846, "Four-day forecasts against the seven-day mean", 23, ink, "bold")
    label(.047, .738, "A    Observed deaths and predictions", 13, ink, "bold")
    label(.537, .738, "B    Weighted interval score relative to baseline", 13, ink, "bold")
    label(.047, .683, "Equal weights across the four highest-ranked models", 10.5, grey)
    label(.537, .683, "A value below 1 favors the ensemble. Lower is better.", 10.5, grey)

    ax = fig.add_axes([.092, .247, .383, .356])
    days = np.arange(4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E2EAED", lw=.8)
    mid = target["predictive_median"]
    ax.axhline(level, lw=1.7, ls=(0, (5, 3)), color=orange, zorder=1)
    ax.errorbar(days, mid, yerr=np.vstack((mid-target["LB"], target["UB"]-mid)),
                color=blue, fmt="o", lw=2, ms=7, capsize=5, capthick=2, zorder=3)
    ax.scatter(days, target["data"], color=ink, edgecolors="white", s=64, zorder=4)
    ax.set(xticks=days, xticklabels=["May 12", "May 13", "May 14", "May 15"], xlim=(-.45, 3.45),
           yticks=[500, 750, 1000, 1250, 1500, 1750, 2000], ylim=(490, 2010))
    if target["LB"].min() < 500 or target["UB"].max() > 2000:
        ax.set_ylim(0, max(2050, target["UB"].max() * 1.04))
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=6, integer=True))
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.tick_params(length=0, colors=grey, labelsize=10, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    handles = [Line2D([], [], marker="o", color=ink, ls="", label="Observed"),
               Line2D([], [], marker="o", color=blue, lw=2, label="Median and 95% PI"),
               Line2D([], [], ls="--", lw=2, color=orange, label="Baseline")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.47, -.18), frameon=False,
              fontsize=9.7, labelcolor=ink, ncol=3, handlelength=1.5, columnspacing=1.2)

    label(.537, .592, "Weighting rule", 10.5, grey, "bold")
    xs = [.76, .837, .914]
    for j, x in enumerate(xs):
        label(x, .592, f"{j+2} ranks", 10, grey, "bold", "center")
    for i, row in enumerate(("Equal", "Akaike", "Inverse calibration WIS", "Softmax calibration WIS")):
        y = .504 - i * .092
        if i % 2 == 0:
            fig.add_artist(Rectangle((.53, y-.046), .425, .092, color="#F1F6F7", lw=0, zorder=0))
        label(.537, y, row, 10.5)
        for j, x in enumerate(xs):
            label(x, y, f"{grid[i,j]:.3f}", 11, ink, "normal", "center")
    fig.add_artist(Line2D([.53, .955], [.55, .55], color="#AEC2CB", lw=.9))
    fig.add_artist(Line2D([.047, .955], [.105, .105], color="#AEC2CB", lw=.9))
    label(.047, .058, "Each score covers May 12–15, 2020. This single origin cannot establish a general ranking of weighting rules.", 10, grey)
    for extension in ("png", "pdf"):
        fig.savefig(destination / f"forecast_comparison.{extension}", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("output-reference/images"))
    parser.add_argument("--output", type=Path, help="Python run directory when images are stored elsewhere")
    args = parser.parse_args()
    draw(args.folder, args.output)
