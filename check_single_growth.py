"""Run from the SubEpiPredict root with python3 check_single_growth.py ../GrowthPredict-Toolbox."""
import argparse
from pathlib import Path
import sys

import numpy as np


def compare_models(sp, gp):
    """Check both onset modes and the conditional scores at fixed parameters."""
    t = np.arange(25)
    y = np.array([10, 4, 7, 8, 10, 12, 17, 20, 31, 35, 40, 46, 52,
                  54, 55, 49, 46, 41, 40, 35, 30, 26, 22, 15, 10])
    inc_gap = aic_gap = 0.
    for initial, K in [(10., 600.), (4., 120.), (60., 2100.)]:
        # GrowthPredict flags -1 through 5. The first row is GGM with p fixed at 1.
        parameters = [(.12, 1, 1, 20), (.62, .74, 1, 20), (.85, .76, 1, K),
                      (.65, .81, 1.65, K), (.23, 1, 1, K), (.19, 1, 1.7, K), (.1, 1, 1, K)]
        for flag, v in enumerate(parameters, start=-1):
            sf = max(0, flag)
            z = [*v, initial]
            if flag <= 0:
                z[3] = 0  # Unused carrying capacity.
            elif flag == 5:
                z = [v[0] * np.log(K / initial), 1, v[0], 1, initial]
            gi, gc = gp.growthIncidenceCurve(z, t, flag, return_cumulative=True)
            if flag == 5:
                exact = initial * np.exp(np.log(K / initial) * (1 - np.exp(-v[0] * t)))
                np.testing.assert_allclose(gc, exact, rtol=2e-6)
                np.testing.assert_allclose(gp.growthIncidenceCurve(z, t + 57, flag), gi, atol=1e-10)
            for mode in (0, 1):
                _, sc, si, _, act = sp.simulateSubepidemic(t, initial, 1, mode, 50000, sf, *v)
                assert act.nSegments == 1 and act.active[0] and np.min(si) > 0
                np.testing.assert_allclose(sc[:, 0], gc, atol=2e-5, rtol=2e-6)
                np.testing.assert_allclose(si, gi, atol=2e-5, rtol=2e-6)
                inc_gap = max(inc_gap, max(abs(si - gi)))
            if initial != y[0]:
                continue
            settings = sp.subepidemicFitSettings(dict(pLB=1, pUB=1) if flag == -1 else {})
            for m in (0, 1, 3, 4, 5):
                ctx = dict(timevect=t, ydata=y, I0=initial, npatches=1, onset_fixed=0,
                           onset_thr=0, flag1=sf, method1=m, odeOptions=None)
                lb, ub, _, _ = sp.subepidemicSearchSpace(1, y, sf, m, settings)
                val, detail = sp.subepidemicObjective([*v, .34, 1.37], ctx)
                assert detail.success, detail.message
                sa, info = sp.subepidemicAICcAdjustment(m, y, initial)
                ga, _ = gp.growthAICcCountAdjustment(m, y, 1)
                sr = sp.getAICc(m, m, 1, sf, 1, val, len(y), 0, sa, ub > lb)
                # First compare exactly the same curve, then compare independent integrations.
                for shared in (True, False):
                    curve, tol = (detail.curve, 1e-7) if shared else (gi, .002)
                    obj = gp.growthObjectiveValue(curve, y, m, .34, 1.37, condition_on_first=True)
                    gr = gp.getAICc(m, m, flag, 1, obj, len(y), ga)
                    assert sr[3:] == gr[3:] and gr[-1] == len(y) - 1
                    assert abs(sr[0] - gr[0]) < tol, (flag, m, sr, gr)
                    if shared:
                        assert abs(val - info.firstPointTerm - obj) < 1e-7
                    aic_gap = max(aic_gap, abs(sr[0] - gr[0]))
    print(f"PASS 42 curve pairs and 35 model-method pairs. Max gaps: incidence {inc_gap:.3g}, AICc {aic_gap:.3g}")


def compare_fits(sp, gp, name, counts, flag, tolerance):
    """Fit independently with each toolbox's default bounds, then compare four leads."""
    y = np.asarray(counts, dtype=float)
    n = y.size
    data = np.column_stack([np.arange(n), y])
    g = gp.fit_model(data, gp.initialParams(y, flag), 1, 10, 1, flag, 4,
                     method1=0, rng=np.random.default_rng(1))
    assert g.flagg > 0, (name, g.flagg)
    ga = gp.getAICc(0, 0, flag, 1, g.fval, n, nFree=g.fitDiagnostics.nFree)[0]
    _, _, size, threshold, par, screen = sp.fittingModifiedLogisticFunctionPatchABC(
        "check.txt", data, 1, np.arange(1, n + 1), 0, flag, 10, method1=0, dist1=0,
        npatches_fixed=1, onset_fixed=0, smoothfactor1=1, calibrationperiod1=n,
        fit_settings=dict(useParallel=False), save=False, plot=False, verbose=False,
        rng=np.random.default_rng(1))
    assert size == 1 and threshold == 0 and screen.candidateFitInfo[0].success
    si = sp.simulateSubepidemic(np.arange(n + 4), y[0], 1, 0, 0, flag, *par[:4])[2]
    gap = max(abs(si[-4:] - g.forecastcurve[-4:]))
    da = abs(screen.AICc_best - ga)
    assert da < .25 and gap < tolerance, (name, da, gap)
    if flag == 0:
        assert par[1] > .995 and abs(par[0] - .12) < .001 and abs(si[-1] - 1787) < 2
    if flag == 3:
        assert abs(par[3] - 9.7064) < .01
    print(f"PASS {name}. AICc gap {da:.4g}, maximum four-lead gap {gap:.4g}", flush=True)


def check_growth_bounds(sp):
    """Exercise revised defaults, the compatibility setting, and count boundaries."""
    def reject(fun, *args, code="InvalidTrajectory"):
        try:
            fun(*args)
        except sp.SubEpiPredictError as err:
            assert err.identifier == "SubEpiPredict:" + code, str(err)
        else:
            raise AssertionError(f"Expected {code} from {fun.__name__}")

    high = np.array([1000., 127., 144., 162.])
    small = [1, 1, 1, 2, 2, 1, 1, 0, 0, 0, 0, 0]
    legacy = sp.subepidemicFitSettings(dict(legacyBounds=True))
    bounds = sp.subepidemicSearchSpace
    for flag in range(6):
        lb, ub, _, seed = bounds(1, np.zeros(4), flag, 0)
        assert np.all(np.isfinite(seed)) and np.all((lb <= seed) & (seed <= ub))
    for flag in range(3):
        assert bounds(1, high, flag, 0)[0][0] == 1e-4
        assert abs(bounds(1, high, flag, 0, legacy)[0][0] - 2.8175) < 1e-12
    for flag in range(1, 6):
        lb, ub, *_ = bounds(1, small, flag, 0)
        old, old_ub, *_ = bounds(1, small, flag, 0, legacy)
        assert lb[3] == 1.000001 and ub[3] == 9000 and old[3] == 20 and old_ub[3] == 1e10
        for mode, ic in enumerate(([60, 1, 1], [20, 20, 20])):
            lb = bounds(3, [60, 10, 5], flag, 0, onset_fixed=mode)[0]
            np.testing.assert_allclose(lb[9:12], np.array(ic) * 1.000001, atol=1e-12, rtol=0)
    custom = sp.subepidemicFitSettings(dict(KLB=0, KUB=80, rLB=.03))
    lb, ub, *_ = bounds(1, high / 20, 1, 0, custom)
    assert lb[0] == .03 and lb[3] > 50 and ub[3] == 80
    custom.KUB = 50
    reject(bounds, 1, high / 20, 1, 0, custom, code="KBounds")
    for K in [20, 50]:
        args = (np.arange(11), 50, 1, 0, 0, 3, .2, 1, 1, K)
        reject(sp.simulateSubepidemic, *args)
        ok, _, _, _, msg = sp.subepidemicSimulateRefit(*args)
        assert not ok and msg

    # No extra cases on rebound, no material drop masked by another patch.
    inc, _ = sp.subepidemicIncidence([10, 1000, 1000 - 1e-7, 1000], 1)
    np.testing.assert_array_equal(inc, [10, 990, 0, 0])
    reject(sp.subepidemicIncidence, [[10, 1e8], [9, 2e8]], 1)
    reject(sp.AddPoissonError, [10, 30, 25, 40], 3, 1)
    y = np.r_[10., np.zeros(11)]
    z = [.2, .7, 0, 200, .3, 1.4]  # a = 0 makes the generalized Richards state constant.
    c = dict(timevect=np.arange(12), I0=10, npatches=1, onset_fixed=0, onset_thr=0, flag1=2, odeOptions=None)
    for m in (0, 1, 3, 4, 5, 6):
        c.update(ydata=y.copy(), method1=m)
        v, detail = sp.subepidemicObjective(z, c)
        assert detail.success and np.array_equal(detail.curve, y)
        assert abs(v + sp.subepidemicAICcAdjustment(m, y, 10)[0]) < 1e-10
        c["ydata"][1] = 1
        v, detail = sp.subepidemicObjective(z, c)
        if m in (0, 6):
            assert detail.success and v == 1
        else:
            assert not detail.success and v == 1e10
    for m in (3, 4, 5):
        assert sp.subepidemicNegativeBinomialNLL([0], [0], .3, 1.4, m) == 0
        assert np.isinf(sp.subepidemicNegativeBinomialNLL([1], [0], .3, 1.4, m))
    # Extend a flat refit by four leads and pass it through bootstrap noise.
    ok, x, inc, _, msg = sp.subepidemicSimulateRefit(np.arange(16), 10, 1, 0, 0, 2, .2, .7, 0, 200)
    assert ok and np.all(x == 10) and np.all(inc[1:] == 0), msg
    for dist in range(1, 6):
        draws = sp.AddPoissonError(np.cumsum(inc), 4, dist, 2, 1.4)
        np.testing.assert_array_equal(draws, np.tile(inc[:, None], (1, 4)))
    t = np.arange(20)
    counts = np.round(np.diff(2000 / (1 + 39 * np.exp(-2 * t)), prepend=0))
    c.update(timevect=t, I0=50, ydata=counts, flag1=3)
    for m in (1, 3, 4, 5):
        c["method1"] = m
        v, detail = sp.subepidemicObjective([2, 1, 1, 2000, .3, 1.4], c)
        assert detail.success and np.isfinite(v) and np.all(detail.curve >= 0), detail.message
    print("PASS rate and capacity bounds, invalid refits, plateau incidence and zero means.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("growth_root", type=Path, help="GrowthPredict repository root")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so all assertions are enabled.")
    sub = Path(__file__).resolve().parent
    growth = args.growth_root.resolve()
    for root, package in [(sub, "subepipredict"), (growth, "growthpredict")]:
        if not (root / "python" / package / "__init__.py").is_file():
            parser.error(f"Could not find {package} under {root / 'python'}")
        sys.path.insert(0, str(root / "python"))
    import subepipredict as sp
    import growthpredict as gp

    check_growth_bounds(sp)
    compare_models(sp, gp)
    print("The small logistic case may trigger GrowthPredict’s automatic rate-bound retry.", flush=True)
    compare_fits(sp, gp, "small logistic", [1, 1, 1, 2, 2, 1, 1, 0, 0, 0, 0, 0], 3, .001)
    high = np.round(np.diff(1000 * np.exp(.12 * np.arange(20)), prepend=0))
    compare_fits(sp, gp, "high initial GGM", high, 0, 2.)
    mpox = np.loadtxt(growth / "forecasting_growthmodels code/input/Most_Recent_Timeseries_US-CDC.txt")[:, 1]
    cumulative = np.loadtxt(sub / "ensemble n-subepidemic code v1.0/input/Cumulative_Most_Recent_Timeseries_US-CDC.txt")[:, 1]
    np.testing.assert_array_equal(mpox, np.diff(cumulative, prepend=0))
    compare_fits(sp, gp, "mpox GLM", mpox[:20], 1, 1.)
    print("PASS single-component consistency (Python)")


if __name__ == "__main__":
    main()
