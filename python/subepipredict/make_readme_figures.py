"""Rebuild the U.S. example figures and four-day weight comparison.

From python/ run: python -m subepipredict.make_readme_figures --parallel
Omit --parallel for a serial run. A matching complete fit can be reused.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

import subepipredict as sp
from ._fit_records import verified_fit
from .fitting import MULTISTART_COLUMNS
from .weight_rules import ensemble_weight_rule


def quickstart_fit(output, parallel=False):
    """Fit or reuse a complete quick-start screen from this revision and settings."""
    opts, _, settings = sp.example_settings(parallel=parallel)
    area, origin = opts.outbreakx, opts.caddate1
    names = sp.OutputNames(opts, area, origin, output)
    try:
        verified_fit(names, opts, "./input", settings=settings)
    except sp.SubEpiPredictError:
        try:
            sp.Run_Fit_subepidemicFramework(area, origin, options=opts, fit_settings=settings,
                                            output_dir=output, plot=False)
        finally:
            sp.shutdown_pool()
        verified_fit(names, opts, "./input", settings=settings)
    return names


def _export(output, stage, dpi, parallel):
    import matplotlib
    import matplotlib.pyplot as plt
    import scipy

    opts, forecast, settings = sp.example_settings(parallel=parallel)
    days = [sp.datevec(sp.datenum(opts.caddate1) + i) for i in range(1, 31)]
    truth = sp.getData(opts.cumulative1, opts.cadtemporal, opts.caddisease, opts.datatype, opts.cadregion,
                       opts.DT, opts.datevecfirst1, opts.datevecend1, days[0], opts.outbreakx, len(days))
    if not np.array_equal(truth[:4], [1589, 1735, 1773, 1665]):
        raise ValueError("Check the U.S. verification snapshot.")
    targets = np.column_stack((days, truth))
    names = quickstart_fit(output, parallel)
    fit = verified_fit(names, opts, "./input", settings=settings)
    if fit.count != opts.topmodelsx:
        raise ValueError("The U.S. example requires all four ranked fits.")
    report = dict(options=opts, output_dir=output, verbose=False)
    issue = dict(**report, fit_settings=settings, options_forecast=forecast, _expected_run_id=fit.runId)

    def save(number, name):
        if not plt.fignum_exists(number) or not plt.figure(number).axes:
            raise ValueError(f"Missing figure {number} for {name}")
        fig = plt.figure(number)
        # Keep the plotter defaults intact for other users. In the README,
        # display integer ranks and leave space around boundary markers.
        if number == 99:
            for ax in fig.axes:
                ax.set_xticks(np.arange(1, fit.count + 1))
        elif name == "model_fit.png":
            for ax in fig.axes[2::3]:
                lo, hi = ax.get_ylim()
                gap = (hi - lo) * 0.045
                ax.set_ylim(lo - gap, hi + gap)
        elif number in (10, 500):
            for ax in fig.axes:
                left, right = ax.get_xlim()
                ax.set_xlim(left - 1, right + 1)
        fig.savefig(stage / name, dpi=dpi, facecolor="white")

    def check_targets(folder, horizon, code):
        info = json.loads((folder / "manifest.json").read_text())
        if (not info["scored"] or info["fitRunId"] != fit.runId or info["horizon"] != horizon
                or info["weight_type1"] != code):
            raise ValueError("Unexpected forecast archive.")
        _, observed = sp.readtable(folder / Path(names.csv("ranked(1)", horizon)).name)
        if not np.array_equal(observed[-horizon:, :4], targets[:horizon]):
            raise ValueError("Check the U.S. verification snapshot and forecast dates.")

    # Each call uses the same verified fit and resets the forecast noise stream.
    rules = [ensemble_weight_rule(code) for code in (-1, 1, 2, 3)]
    archives = []
    can_weight = True
    with (stage / "ensemble_scores_4day.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("WeightCode", "Rule", "Members", "MAE", "MSE", "Coverage95Pct", "WIS",
                         "RelativeWIS", "ForecastArchive", "Status"))
        for code, rule in rules:
            if code >= 2 and not can_weight:
                for size in range(2, fit.count + 1):
                    writer.writerow((code, rule, size, *([np.nan] * 5), "",
                                     "Skipped. A member lacks positive finite calibration WIS."))
                continue
            _, _, baseline, scores = sp.plotForecast_subepidemicFramework(
                forecastingperiod_pass=4, weight_type1_pass=rule, plot=False, _archive_paths=archives, **issue)
            if not baseline.size or not np.isclose(baseline[0], 63.5, atol=1e-8, rtol=0):
                raise ValueError("Expected the four-day U.S. baseline MAE of 63.5.")
            folder = Path(archives[-1])
            if code == -1:
                _, cal = sp.readtable(folder / Path(names.csv("performance-calibration-topRanked")).name)
                can_weight = len(cal) == fit.count and np.all(np.isfinite(cal[:, 4]) & (cal[:, 4] > 0))
            check_targets(folder, 4, code)
            rows = scores[(scores[:, 1] == 4) & (scores[:, 0] > 100)]
            if not np.array_equal(rows[:, 0], np.arange(102, 101 + fit.count)) or not np.isfinite(rows).all():
                raise ValueError(f"Incomplete ensemble scores for {rule}.")
            for row in rows:
                writer.writerow((code, rule, int(row[0] - 100), *row[2:7], folder.name, "Scored"))

    ranked = sp.plotFit_subepidemicFramework(**report, fit_settings=settings)
    save(301 + fit.count, "model_fit.png")
    save(301, "parameters.png")

    ranking = sp.plotRankings_subepidemicFramework(**report)
    if not np.allclose(ranked[:, 5], ranking[:, 1], rtol=0, atol=1e-7):
        raise ValueError("AICc values disagree between the ranked fit and the screen.")
    save(99, "rankings.png")
    save(100, "ranking_profiles.png")
    profile = sp.plotThresholdSensitivity(names.abc_mat())
    if profile is None:
        raise ValueError("The U.S. example requires an adaptive threshold profile.")
    save(profile.number, "threshold-sensitivity.png")

    sp.plotForecast_subepidemicFramework(forecastingperiod_pass=30, weight_type1_pass="equal",
                                         _archive_paths=archives, **issue)
    check_targets(Path(archives[-1]), 30, -1)
    save(10, "ranked_forecasts.png")
    save(500, "ensembles.png")
    verified_fit(names, opts, "./input", settings=settings, expected_run=fit.runId)
    trace = sp.load_mat(names.abc_mat()).multiStartDiagnostics
    if not trace.size or trace[-1, 0] != 2 or trace[-1, -1] not in (0, 1):
        raise ValueError("The saved screen lacks the independent optimization check.")
    verification = {key: float(value) if np.isfinite(value) else None
                    for key, value in zip(MULTISTART_COLUMNS, trace[-1])}
    if not verification["stable"]:
        print("Review the independent optimization warning before interpreting the figures.", file=sys.stderr)
    info = dict(version=sp.__version__, fitRunId=fit.runId, options=opts.as_dict(),
                exportEnvironment=dict(python=sys.version.split()[0], numpy=np.__version__,
                                       scipy=scipy.__version__, matplotlib=matplotlib.__version__),
                verificationStable=bool(verification["stable"]), verification=verification,
                baselineMAE4=float(baseline[0]),
                fitSettings=sp.subepidemicFitSettings(settings), AICc=ranked[:, 5].tolist(),
                forecastDays=30, forecastWeights="equal", comparisonDays=4, comparisonRules=rules,
                forecastArchives=[str(Path(p).resolve().relative_to(output.resolve())) for p in archives])
    (stage / "README_figures_info.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    if can_weight:
        from .plot_example_scores import draw
        draw(stage, output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output", type=Path, default=Path("output-reference"), help="fit and report directory")
    parser.add_argument("--images", type=Path, help="figure directory (default: images under --output)")
    parser.add_argument("--parallel", action="store_true", help="run the local solves on a process pool")
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args(argv)
    if args.dpi < 1:
        parser.error("--dpi must be positive")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    images = args.images or args.output / "images"
    images.mkdir(parents=True, exist_ok=True)
    # Stage all outputs so a failed report cannot mix new panels into an old set.
    with TemporaryDirectory(dir=images) as tmp:
        stage = Path(tmp)
        try:
            _export(args.output, stage, args.dpi, args.parallel)
        finally:
            plt.close("all")
        # A skipped WIS rule leaves no complete comparison panel for this run.
        for suffix in ("png", "pdf"):
            name = "forecast_comparison." + suffix
            if not (stage / name).exists() and (images / name).exists():
                raise ValueError("Choose a new --images folder. The old comparison cannot be refreshed.")
        for path in sorted(stage.iterdir()):
            path.replace(images / path.name)
            print("wrote", images / path.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
