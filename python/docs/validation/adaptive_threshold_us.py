"""Recheck one local minimum in the U.S. quick start, using the archived m5 fit.

Run in an editable install from the repository root. The first two grid fits
come from quickstart_python_m5.csv. Refit the right neighbor, then run the
same adaptive routine as the full screen. This is a check of one bracket,
so it does not replace a full fit, model selection or forecast evaluation.
"""

import argparse
from pathlib import Path

import numpy as np
import subepipredict as sp
from subepipredict.io import writetable
from subepipredict.refinement import PROFILE_COLUMNS, refine_screen


def check(rounds, figure=None, profile_path=None):
    folder = Path(__file__).resolve().parent
    inputs = folder.parents[2] / "ensemble n-subepidemic code v1.0" / "input"
    cumulative = np.loadtxt(inputs / "cumulative-daily-coronavirus-deaths-USA-05-11-2020.txt")
    y = np.diff(cumulative[:, 51], prepend=0.)
    reference = np.genfromtxt(folder / "quickstart_python_m5.csv", delimiter=",", names=True)
    grid = sp.onsetThresholdGrid(y, 7)
    # The first positive value (0.5) is already reached at time zero.
    thresholds = np.r_[0., grid[grid > y[0]][:2]]
    cfg = sp.subepidemicFitSettings(dict(
        adaptiveThreshold=True, refineMaxMinima=1, refineMaxRounds=rounds, useParallel=False,
    ))
    lo, hi, log, seed = sp.subepidemicSearchSpace(2, y, 1, 3, cfg)
    ctx = sp.Struct(timevect=np.arange(y.size, dtype=float), ydata=y, I0=y[0], npatches=2,
                    onset_fixed=0, flag1=1, method1=3, odeOptions=sp.subepidemicOdeOptions())
    rng = np.random.default_rng(1)
    adjustment = sp.subepidemicAICcAdjustment(3, y, y[0])[0]

    def score(q, params):
        ctx.onset_thr = q
        value, detail = sp.subepidemicObjective(params, ctx)
        assert detail.success and detail.nActive == 2
        aicc, fit, penalty, *_ = sp.getAICc(3, 3, 2, 1, 1, value, y.size, 0, adjustment, hi > lo)
        return aicc, (fit, penalty), max(detail.activation.time)

    ranks = np.column_stack([np.full(3, 2.), thresholds, np.zeros(3)])
    params = np.zeros((3, seed.size))
    terms = np.zeros((3, 2))
    for i, rank in enumerate([2, 1]):
        rows = reference[reference["rank"] == rank]
        np.testing.assert_allclose(rows["onset_threshold"], thresholds[i], rtol=1e-12)
        params[i] = np.r_[rows["r"], rows["p"], rows["a"], rows["K"], rows["alpha"][0], 0.]
        ranks[i, 2], terms[i], _ = score(thresholds[i], params[i])
        np.testing.assert_allclose(ranks[i, 2], rows["AICc"], atol=1e-5, rtol=0.)

    ctx.onset_thr = thresholds[2]
    starts = np.vstack([params[1], params[0], seed])
    params[2], _, info = sp.fitSubepidemicModel(ctx, seed, lo, hi, log, starts, 0, cfg, rng)
    assert info.success and info.nActive == 2
    ranks[2, 2], terms[2], _ = score(thresholds[2], params[2])
    assert np.argmin(ranks[:, 2]) == 1

    profile, summary = refine_screen(
        ranks, params, terms, ranks[:, :2].copy(), sp.movmean(y, 7).sum(),
        ctx, y, 3, cfg, sp.fitSubepidemicModel, rng,
    )
    assert len(summary) == 1 and profile[:, 8].sum() == 1
    assert summary[0, 4] < summary[0, 3] and len(profile) <= 1 + 2 * cfg.refineMaxRounds
    selected = profile[profile[:, 8] == 1][0]
    aicc, parts, onset = score(ranks[1, 1], params[1])
    np.testing.assert_allclose([ranks[1, 1], aicc, onset], selected[3:6], atol=1e-6, rtol=0.)
    np.testing.assert_allclose(terms[1], parts, atol=1e-6, rtol=0.)
    if profile_path is not None:
        writetable(profile_path, profile, PROFILE_COLUMNS)
    if figure is not None:
        import matplotlib.pyplot as plt

        fig = sp.plotThresholdSensitivity(profile)
        fig.savefig(figure, dpi=160)
        plt.close(fig)
    print("round    threshold         AICc     onset (days)   selected")
    for row in profile:
        print(f"{row[2]:5.0f} {row[3]:12.6f} {row[4]:12.6f} {row[5]:16.6f} {row[8]:10.0f}")
    print(f"Stop code {summary[0, 6]:.0f}. AICc improvement {summary[0, 3]-summary[0, 4]:.6f}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=sp.subepidemicFitSettings().refineMaxRounds,
                        help="Maximum number of refinement rounds (default %(default)s).")
    parser.add_argument("--figure", type=Path, help="Save the two-panel figure, e.g. us-profile.png.")
    parser.add_argument("--profile", type=Path, help="Save the nine-column CSV for MATLAB or Python.")
    args = parser.parse_args()
    check(args.rounds, args.figure, args.profile)
