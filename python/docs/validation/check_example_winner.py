"""Repeat independent verification at the selected U.S. threshold only.

Run from python/ after subepipredict.make_readme_figures. Uses the same
verification function as the m13 search. It leaves the screen, fitted
parameters, original stability flag and forecast archives unchanged.
"""
import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import subepipredict as sp
from subepipredict._fit_records import verified_fit
from subepipredict.fitting import _extra_search
from subepipredict.model import subepidemicOdeOptions
from subepipredict.utils import Struct, _stage_rng


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("output-reference"), help="completed fit directory")
    parser.add_argument("--parallel", action="store_true", help="match a parallel U.S. fit")
    parser.add_argument("--csv", type=Path, help="new results file (default: winner_checks.csv under --output)")
    args = parser.parse_args()
    opts, _, overrides = sp.example_settings(parallel=args.parallel)
    names = sp.OutputNames(opts, opts.outbreakx, opts.caddate1, args.output)
    fit = verified_fit(names, opts, "./input", settings=overrides)
    s = sp.load_mat(names.abc_mat())
    if s.fitRunId != fit.runId or s.multiStartDiagnostics[-1, 0] != 2:
        raise ValueError("Expected the verified U.S. adaptive screen and independent check.")
    ctx = Struct(timevect=s.timevect.ravel(), ydata=s.ydata.ravel(), I0=s.I0.item(),
                 onset_fixed=opts.onset_fixed, flag1=opts.flag1, method1=opts.method1,
                 odeOptions=subepidemicOdeOptions())
    rows = [[fit.runId, "original", 1, int(s.refinementSettings.enhancedStarts.item()),
             *s.multiStartDiagnostics[-1].tolist()]]
    try:
        # Pair the seed labels across budgets. Each budget generates a new
        # Latin hypercube, so the smaller set is not a prefix of the larger.
        for budget in (60, 180):
            settings = sp.subepidemicFitSettings(dict(overrides, enhancedStarts=budget))
            for seed in (2, 5, 11):
                result = _extra_search(0, 2, s.RMSES.copy(), s.PS.copy(), s.rankingComponents.copy(),
                                       ctx, s.data.ravel(), opts.dist1, settings, _stage_rng(seed, "search"))
                rows.append([fit.runId, "fixed_threshold", seed, budget, *result])
                print(f"Seed {seed}, {budget} starts, AICc {result[4]:.6f}, "
                      f"onset {result[6]:.4f}, stable {int(result[-1])}", flush=True)
    finally:
        sp.shutdown_pool()
    verified_fit(names, opts, "./input", settings=overrides, expected_run=fit.runId)
    path = args.csv or args.output / "winner_checks.csv"
    with path.open("x", newline="", encoding="utf-8") as dest:
        writer = csv.writer(dest)
        writer.writerow(["fitRunId", "check", "seed", "freshStarts", *s.multiStartDiagnosticsColumns])
        for row in rows:
            writer.writerow(row[:4] + [float(value) for value in row[4:]])
    print(path)


if __name__ == "__main__":
    main()
