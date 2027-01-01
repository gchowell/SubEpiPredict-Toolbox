"""Named component bounds and kernel-specific parameters from screen through reports."""

import csv

import numpy as np
import pytest

import subepipredict as sp
from subepipredict.io import readtable

Y = np.array([2, 5, 4, 6, 5, 6, 4, 5, 6, 4, 6, 4, 5], dtype=float)


@pytest.mark.parametrize("flag,growth", list(enumerate(("rp", "rpK", "rpaK", "rK", "raK", "rK"))))
def test_active_coordinates_match_search_starts_and_aicc(flag, growth):
    cfg = dict(pLB=.2, pUB=.8, aLB=.3, aUB=2, KLB=10, KUB=1000)
    for method in (0, 1, 3, 4, 5, 6):
        used, placeholder = sp.subepidemicParameterMask(2, flag, method)
        expected = [letter in growth for letter in "rrppaaKK"] + [method in (3, 4, 5), method == 5]
        np.testing.assert_array_equal(used, expected)
        lo, hi, log_scale, seed = sp.subepidemicSearchSpace(2, Y, flag, method, cfg, 1)
        np.testing.assert_array_equal(hi > lo, expected)
        np.testing.assert_array_equal(seed[~used], placeholder[~used])
        assert not log_scale[~used].any()
        mapping = sp.subepidemicUnitMap("make", dict(z0=seed, LB=lo, UB=hi, isLog=log_scale))
        starts = sp.subepidemicStartPoints(mapping, 2, 1, rng=17)
        assert np.all(starts[:, ~used] == placeholder[~used])
        assert sp.get_nparams(method, method, 2, flag, 1, 1, hi > lo) == sum(expected) + (method in (0, 6))


def test_inapplicable_overrides_leave_random_starts_unchanged():
    def fits(cfg):
        lo, hi, log_scale, seed = sp.subepidemicSearchSpace(3, Y, 0, 1, cfg)
        mapping = sp.subepidemicUnitMap("make", dict(z0=seed, LB=lo, UB=hi, isLog=log_scale))
        return sp.subepidemicStartPoints(mapping, 5, 2, rng=73)

    np.testing.assert_array_equal(fits({}), fits(dict(aLB=.3, aUB=1.1, KLB=2, KUB=1000)))


def test_sort_only_when_effective_bounds_match():
    p = np.array([4, 1, .8, .7, 1, 1, 80, 90, 0, 0])
    lo = np.array([.01, .01, 0, 0, 1, 1, 10, 10, 0, 0])
    hi = np.array([5, 5, 1, 1, 1, 1, 100, 100, 0, 0])
    q, group, changed = sp.subepidemicOrderLabels(p, 2, 1, 0, 2, lo, hi)
    assert changed[0] and group.tolist() == [0, 1]
    np.testing.assert_equal(q, [1, 4, .7, .8, 1, 1, 90, 80, 0, 0])
    # Overlap alone is insufficient. Both vectors fit the box but the slots are distinct.
    hi[7] = 110
    q, group, changed = sp.subepidemicOrderLabels(p, 2, 1, 0, 2, lo, hi)
    assert not changed[0] and not group.size
    np.testing.assert_equal(q, p)
    # Threshold reached at time zero, equal initial states but distinct limits.
    lo[0], hi[0], hi[1] = 4, 4, 3
    np.testing.assert_equal(sp.subepidemicOrderLabels(p, 2, 0, 0, 1, lo, hi)[0], p)


def test_solver_applies_mask_to_a_directly_supplied_box():
    ctx = sp.Struct(npatches=1, flag1=0, method1=0, onset_fixed=1, onset_thr=0, I0=Y[0],
                    timevect=np.arange(len(Y)), ydata=Y, odeOptions=sp.subepidemicOdeOptions())
    z = np.array([4, 0, 1, 20, 0, 0])
    fit, _, info = sp.fitSubepidemicModel(ctx, z, z, [4, 0, 6, 1000, 1, 1], np.zeros(6, dtype=bool))
    assert info.success and info.nFree == 0
    np.testing.assert_equal(fit, z)


def test_named_bounds_and_unused_overrides_through_refits_and_reports(tmp_path):
    origin = "01-13-2020"
    np.savetxt(tmp_path / ("daily-demo-cases-X-" + origin + ".txt"), Y, fmt="%d")
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="X", DT=1,
        datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 13], caddate1=origin, smoothfactor1=1,
        calibrationperiod1=Y.size, method1=1, dist1=1, flag1=0, npatches_fixed=2, onset_fixed=1,
        topmodelsx=1, numstartpoints=1, B=6,
    )
    cfg = dict(pLB=0, pUB=0, rLB=[4, .01], rUB=[4, 3], aLB=.3, aUB=1.5, KLB=10, KUB=1000,
               enhancedStarts=2, rngSeed=1, useParallel=False, notIdentifiedRatio=np.inf)
    kw = dict(options=opts, fit_settings=cfg, input_dir=tmp_path, output_dir=tmp_path, plot=False, verbose=False)
    result = sp.Run_Fit_subepidemicFramework(1, origin, **kw)[0]
    best = result.ranked[0]
    diag = best.bootstrapDiagnostics
    assert best.npatches == 2 and best.P0[0] == 4 and .01 <= best.P0[1] <= 3
    assert np.all(best.Phatss >= diag.searchLB) and np.all(best.Phatss <= diag.searchUB)
    assert np.all(best.Phatss[:, 0] == 4) and np.all(best.Phatss[:, 6:8] == 20)
    np.testing.assert_array_equal(diag.parameterMask, [True] * 4 + [False] * 6)
    assert diag.identifiability.name == ["r_1", "r_2", "p_1", "p_2"]
    assert diag.identifiability.fixed.tolist() == [True, False, True, True]
    sp.plotFit_subepidemicFramework(1, origin, **kw)
    for letter in "aK":
        _, values = readtable(next(tmp_path.glob("param-" + letter + "-ranked(1)-*.csv")))
        assert values.shape == (2, 7) and np.isnan(values[:, 1:]).all()
    with next(tmp_path.glob("PII-ranked(1)-*.csv")).open(newline="") as file:
        assert [row["parameter"] for row in csv.DictReader(file)] == diag.identifiability.name
