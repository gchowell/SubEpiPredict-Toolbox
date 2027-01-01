"""One-component regression test. Run from the SubEpiPredict repository root.

    python3 check_spatial_wave.py ../SpatialWavePredict-Toolbox --bootstraps 10

Both Python runners read the same bundled Singapore SARS observations. Each
generates its own starts, bootstrap replicates and forecasts. No mocking or
precomputed draws. Inputs and temporary outputs stay outside the source files.
"""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np


CASES = {(0, 0): "LS / normal", (0, 1): "LS / Poisson", (0, 2): "LS / empirical NB",
         (1, 1): "Poisson MLE", (3, 3): "NB linear", (4, 4): "NB quadratic",
         (5, 5): "NB power", (6, 6): "LAD / Laplace", (6, 1): "LAD / Poisson"}


def run_side(pkg, spatial, case, args, inputs, outputs):
    method, dist = case
    preset = pkg.options_SARS() if spatial else pkg.options_SARSsingapore2003()
    opts = preset.replace(npatches_fixed=1, topmodelsx=1, onset_fixed=args.onset,
                          numstartpoints=args.starts, B=args.bootstraps, flag1=1,
                          caddate1="04-21-2003", calibrationperiod1=56,
                          method1=method, dist1=dist, smoothfactor1=args.span)
    settings = dict(rngSeed=args.seed, bootstrapStarts=args.bootstrap_starts,
                    firstThresholdStartFactor=1, fitMaxAttempts=1, useParallel=args.parallel)
    if spatial:
        settings.update(weekdayAdjustment=False, modelErrorIntervals=False)
        fit = pkg.Run_SW_subepidemicFramework
        forecast = pkg.plotForecast_SW_subepidemicFramework
    else:
        # Match SW-20's search budget for this comparison only.
        settings.update(adaptiveMultiStart=False, adaptiveThreshold=False)
        fit = pkg.Run_Fit_subepidemicFramework
        forecast = pkg.plotForecast_subepidemicFramework
    kw = dict(options=opts, fit_settings=settings, input_dir=str(inputs),
              output_dir=str(outputs), plot=False, verbose=False)
    result = fit(opts.outbreakx, opts.caddate1, **kw)[0]
    rank = result.ranked[0]
    if (result.RMSES.shape[0] != 1 or result.RMSES[0, 0] != 1 or result.RMSES[0, 1] != 0
            or rank.curves.shape != (56, args.bootstraps)
            or rank.Phatss.shape[0] != args.bootstraps or np.any(rank.bootstrapDiagnostics.usedFallback)):
        raise AssertionError(f"{pkg.__name__}: unexpected rank, bootstrap count or fallback")
    scores = forecast(opts.outbreakx, opts.caddate1, 14, 1, **kw)[0]

    def table(pattern):
        file, = outputs.glob(pattern)
        return np.loadtxt(file, delimiter=",", skiprows=1)[-14:]

    def common(values):
        if not spatial:
            return values
        if np.any(values[..., 4] != 0):
            raise AssertionError("Single-component q must be zero during fitting and refitting")
        return np.delete(values, 4, axis=-1)

    return dict(data=rank.data1, parameters=common(rank.P0), fit=rank.bestfit,
                AICc=result.RMSES[0, -1], draws=rank.curves, refits=common(rank.Phatss),
                forecasts=table("ranked(1)-*.csv"), quantiles=table("quantile-ranked(1)-*.csv")[:, :23],
                scores=scores)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spatial_root", type=Path, help="SpatialWavePredict repository root")
    parser.add_argument("--bootstraps", type=int, default=10)
    parser.add_argument("--starts", type=int, default=6)
    parser.add_argument("--bootstrap-starts", type=int, default=1)
    parser.add_argument("--seed", type=int, default=1307)
    parser.add_argument("--span", type=int, default=7)
    parser.add_argument("--onset", type=int, choices=(0, 1), default=0)
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument("--case", choices=[f"{m},{d}" for m, d in CASES], help="e.g. 0,2")
    args = parser.parse_args()
    if args.bootstraps < 2 or min(args.starts, args.bootstrap_starts) < 0:
        parser.error("Use at least two bootstrap draws and nonnegative starting point counts.")
    roots = [Path(__file__).resolve().parent / "python", args.spatial_root.resolve() / "python"]
    sys.path[:0] = [str(p) for p in roots]
    import subepipredict as sp
    import spatialwavepredict as sw
    for pkg, root in zip((sp, sw), roots):
        if Path(pkg.__file__).resolve().parent.parent != root:
            raise ImportError(f"Expected {pkg.__name__} under {root}")
        print(pkg.__name__, pkg.__version__)
    inputs = sp.example_input_dir()
    count = 0
    for case, name in CASES.items():
        if args.case and case != tuple(map(int, args.case.split(","))):
            continue
        with TemporaryDirectory() as tmp:
            a = run_side(sp, False, case, args, inputs, Path(tmp)/"m")
            b = run_side(sw, True, case, args, inputs, Path(tmp)/"sw")
        if a["quantiles"].shape != (14, 23) or a["forecasts"].shape[0] != 14:
            raise AssertionError("Expected 14 leads and 23 quantiles")
        for key, values in a.items():
            if not np.isfinite(values).all() or not np.isfinite(b[key]).all():
                raise AssertionError(f"{name}: nonfinite {key}")
            np.testing.assert_array_equal(values, b[key], err_msg=f"{name}: {key}")
        count += 1
        print(f"PASS {case} {name}", flush=True)
    print(f"PASS {count} configurations, {count * args.bootstraps} paired refits, "
          "14 leads, 23 quantiles. All differences zero.")


if __name__ == "__main__":
    main()
