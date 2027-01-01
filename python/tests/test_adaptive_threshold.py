"""Regression tests for adaptive multistart and onset threshold refinement."""
from pathlib import Path

import numpy as np
import pytest
from scipy.io import loadmat
from scipy.stats import poisson

import subepipredict as sp
from subepipredict.refinement import _Point, _midpoint, _minima, _refine_bracket

# Same series as the MATLAB / Octave fixed-rate check. Each component has
# constant rate 2. For a threshold of 8 the delayed component starts at 3.5.
Y = np.array([1., 2, 2, 2, 3] + [4.] * 11)
FIXED = dict(rLB=2, rUB=2, pLB=0, pUB=0)


def screen(settings=None, y=Y, n=2, synchronous=0, folder=None, seed=1):
    t = np.arange(len(y))
    # Hold the optimization budget fixed when comparing a grid to its refinement.
    baseline = dict(adaptiveThreshold=False, adaptiveMultiStart=False, **FIXED)
    return sp.fittingModifiedLogisticFunctionPatchABC(
        "verification.txt", np.c_[t, y], 1, t + 1, 5, 0, 2, method1=1, dist1=1,
        npatches_fixed=n, onset_fixed=synchronous, smoothfactor1=1, calibrationperiod1=len(y),
        fit_settings={**baseline, **(settings or {})}, output_dir=str(folder), save=folder is not None,
        plot=False, verbose=False, rng=seed,
    )


@pytest.mark.parametrize("key,bad", [
    ("adaptiveMultiStart", 2), ("adaptiveMultiStart", "false"), ("enhancedStarts", 0),
    ("enhancedStarts", 0.5), ("enhancedStarts", True), ("enhancedStarts", np.inf),
    ("plotThresholdSensitivity", 2), ("adaptiveThreshold", 2), ("adaptiveThreshold", "on"), ("refineMaxMinima", 0),
    ("refineMaxMinima", 2.5), ("refineMaxRounds", -1), ("refineMaxRounds", float("inf")),
    ("refineMaxRounds", True), ("refineOnsetTol", -0.01), ("refineAICcTol", np.nan),
    ("refineAICcTol", np.inf), ("refineOnsetTol", "0.1"),
])
def test_invalid_settings(key, bad):
    with pytest.raises(sp.SubEpiPredictError, match=key):
        sp.subepidemicFitSettings({key: bad})


def test_refinement_options_invalidate_cache():
    default = sp.subepidemicFitSettings()
    assert default.adaptiveThreshold and not default.plotThresholdSensitivity
    assert default.adaptiveMultiStart and default.enhancedStarts == 60
    assert default.refineMaxRounds == 10
    base = sp.subepidemicFitSignature()
    for key, value in dict(adaptiveThreshold=False, adaptiveMultiStart=False, enhancedStarts=10,
                           refineMaxRounds=1, refineMaxMinima=1,
                           refineAICcTol=0, refineOnsetTol=0).items():
        same, differences = sp.subepidemicFitSignature(base, settings={key: value}, compare=True)
        assert not same and differences == [key]
    old = sp.Struct(fitRevision="m5", settings=base.settings)
    assert not sp.subepidemicFitSignature(old, compare=True)[0]


def test_single_component_and_synchronous_are_unchanged():
    for n, sync in ((1, 0), (2, 1)):
        a = screen(n=n, synchronous=sync)
        b = screen(dict(adaptiveThreshold=True), n=n, synchronous=sync)
        for j in range(5):
            np.testing.assert_array_equal(a[j], b[j])
        assert b[-1].refinementProfile.shape == (0, 9)
        assert b[-1].refinementSummary.shape == (0, 7)


def test_minima_are_distinct_deterministic_and_capped():
    scores = np.array([1., 3, 2, 2, np.inf, 1, 4, 0.25])
    assert _minima(scores, 3).tolist() == [7, 0, 5]
    assert _minima(scores, 8).tolist() == [7, 0, 5, 2]
    assert _minima(np.array([np.inf, np.inf]), 1).size == 0
    assert _minima(np.array([1.]), 1).tolist() == [0]
    assert _midpoint(0., 6., 5.) == 5.5
    assert _midpoint(0., 5., 5.) is None
    assert _midpoint(4., np.nextafter(4., 5.), 1.) is None


def test_invalid_or_partial_trials_do_not_replace_parent_or_fake_convergence():
    center = _Point(4., 10., np.ones(10), (8., 2.), 1., True, 2)
    def evaluate(q, warm):
        assert len(warm) == 1
        return _Point(q) if q < 4 else _Point(q, success=True, active=1)
    cfg = sp.subepidemicFitSettings(dict(refineMaxRounds=3))
    best, trace, summary = _refine_bracket(2, _Point(0), center, _Point(8), 1, cfg, evaluate)
    assert best is center and summary[-2:] == [3, 2]
    assert len(trace) == 7 and trace[0][-1] == 1
    assert all(np.isnan(row[4]) and row[-1] == 0 for row in trace[1:])
    assert len(set(row[3] for row in trace)) == len(trace)


def test_tolerances_and_exhausted_bracket():
    parent = _Point(4., 1., np.ones(10), (0., 1.), 4., True, 2)
    def evaluate(q, warm):
        return _Point(q, 1., np.ones(10), (0., 1.), q, True, 2)
    cfg = sp.subepidemicFitSettings(dict(refineMaxRounds=5, refineOnsetTol=0.5, refineAICcTol=0))
    best, trace, summary = _refine_bracket(2, _Point(0), parent, _Point(8), 1, cfg, evaluate)
    # No objective improvement alone is insufficient. Wait for the onset to settle.
    assert best is parent and summary[-2:] == [3, 1]
    assert [row[3] for row in trace] == [4, 2, 6, 3, 5, 3.5, 4.5]
    point = _Point(0., 1., np.ones(10), (0., 1.), 0., True, 2)
    _, trace, summary = _refine_bracket(2, _Point(0), point, _Point(1), 1, cfg, evaluate)
    assert len(trace) == 1 and summary[-2:] == [0, 3]


def test_original_screen_and_analytic_trajectory(tmp_path):
    plain, _, *_, original = screen(folder=tmp_path / "plain")
    assert not list((tmp_path / "plain").glob("*.csv"))
    assert original.refinementProfile.size == 0
    assert original.multiStartDiagnostics.shape == (0, 11)
    cfg = dict(adaptiveThreshold=True, refineMaxRounds=8, refineOnsetTol=0.01)
    ranked, params, n, threshold, p, diag = screen(cfg, folder=tmp_path / "adaptive")
    np.testing.assert_array_equal(diag.coarseRMSES, plain)
    np.testing.assert_array_equal(diag.thresholdDiagnostics, original.thresholdDiagnostics)
    assert len(ranked) == len(plain) and ranked[0, 2] < plain[0, 2]
    assert np.all(ranked[:, 2] <= plain[:, 2] + 1e-10)
    np.testing.assert_allclose(diag.rankingComponents.sum(1), ranked[:, 2])
    assert n == 2 and abs(threshold - 8) < 0.03
    np.testing.assert_equal(p, params[0])
    t = np.arange(len(Y))
    start = (threshold - 1) / 2
    means = np.diff(2*t + 2*np.maximum(t-start, 0))
    np.testing.assert_allclose(diag.bestfit[1:], means, atol=1e-6)
    # Only the grid threshold is free, on 15 observations conditional on Y[0].
    expected = -2*poisson.logpmf(Y[1:], means).sum() + 2 + 4/13
    assert ranked[0, 2] == pytest.approx(expected, abs=1e-6)
    assert diag.refinementSummary.shape == (1, 7)
    marked = diag.refinementProfile[diag.refinementProfile[:, 8] == 1]
    assert len(marked) == 1 and marked[0, 3] == threshold
    assert marked[0, 5] == pytest.approx(start, abs=1e-7)
    saved = loadmat(diag.file)
    for label in ("refinementProfile", "refinementSummary"):
        values = diag[label]
        csv_path = Path(diag.file).with_suffix("").as_posix() + "-" + label + ".csv"
        names, tab = sp.readtable(csv_path)
        assert names == diag[label + "Columns"]
        np.testing.assert_allclose(tab, values, atol=1e-10)
        np.testing.assert_array_equal(saved[label], values)
    np.testing.assert_array_equal(saved["coarseRMSES"], plain)
    np.testing.assert_array_equal(saved["RMSES"], ranked)
    np.testing.assert_array_equal(saved["PS"], params)
    # The same origin with refinement switched off cannot leave stale probes.
    screen(folder=tmp_path / "adaptive")
    for path in (tmp_path / "adaptive").glob("*.csv"):
        assert len(path.read_text().splitlines()) == 1


def test_round_limit_preserves_parent_when_no_probe_improves_it():
    # At round four the closest midpoint still fits worse than the initial grid.
    ranked, _, _, _, _, diag = screen(dict(adaptiveThreshold=True, refineMaxRounds=4))
    np.testing.assert_array_equal(ranked, diag.coarseRMSES)
    assert diag.refinementSummary[0, 6] == 2 and diag.refinementProfile[0, 8] == 1


def test_independent_budgets_per_component_count_and_preserved_rng():
    y = np.array([1., 2, 2, 2, 3, 4, 4, 5] + [6.] * 8)
    a, b = np.random.default_rng(31), np.random.default_rng(31)
    coarse = screen(y=y, n=3, seed=a)
    result = screen(dict(adaptiveThreshold=True, refineMaxMinima=1, refineMaxRounds=2), y=y, n=3, seed=b)
    diag = result[-1]
    np.testing.assert_array_equal(coarse[0], diag.coarseRMSES)
    np.testing.assert_equal(a.random(10), b.random(10))
    assert diag.refinementSummary[:, 0].tolist() == [2, 3]
    for n in [2, 3]:
        rows = diag.refinementProfile[diag.refinementProfile[:, 0] == n]
        assert len(rows) <= 5 and sum(rows[:, 8]) == 1
        assert len(np.unique(rows[:, 3])) == len(rows)
        assert np.all((rows[:, 3] == 0) | (rows[:, 3] > 1))


@pytest.mark.slow
def test_optimized_fit_flows_to_conditional_bootstrap():
    cfg = dict(adaptiveMultiStart=True, enhancedStarts=3, adaptiveThreshold=True,
               refineMaxMinima=1, refineMaxRounds=5,
               rLB=[2., 1.5], rUB=[2., 2.5], pLB=0, pUB=0)
    ranked, params, n, q, p, diag = screen(cfg)
    assert n == 2 and ranked[0, 2] < diag.coarseRMSES[0, 2]
    verification = diag.multiStartDiagnostics[-1]
    assert verification[0] == 2 and verification[-1] == 1
    np.testing.assert_equal(verification[1:3], [n, q])
    assert min(verification[3:5]) == ranked[0, 2]
    assert abs(p[1] - 1.9973586) < 1e-4 and q == pytest.approx(7.95625)
    t = np.arange(len(Y))
    boot = sp.fittingModifiedLogisticFunctionPatchMultiple(
        ranked, params, np.c_[t, Y], 1, t + 1, 5, 0, 2, 1,
        method1=1, dist1=1, onset_fixed=0, smoothfactor1=1, fit_settings=cfg,
        rng=13, plot=False, verbose=False,
    )
    assert boot[1] == n and boot[2] == q and boot[7] == pytest.approx(ranked[0, 2])
    np.testing.assert_allclose(boot[6], p)
    np.testing.assert_allclose(boot[4], diag.bestfit.ravel(), atol=1e-6)


def test_constant_cumulative_grid_has_no_duplicate_thresholds():
    y = np.r_[5., np.zeros(14)]
    ranks, *_, diag = screen(dict(adaptiveThreshold=True), n=3, y=y)
    for matrix in (ranks, diag.coarseRMSES, diag.thresholdDiagnostics):
        assert len(matrix) == len(np.unique(matrix[:, :2], axis=0))


@pytest.mark.parametrize("lower,center,upper,minimum", [(0., 0., 8., 2.), (2., 6., 10., 9.)])
def test_boundary_local_minima_can_move_inward_or_beyond_last_grid_point(lower, center, upper, minimum):
    def test_point(q):
        return _Point(q, (q-minimum)**2, np.ones(10), (0., 1.), q, True, 2)
    cfg = sp.subepidemicFitSettings(dict(refineMaxRounds=5))
    best, trace, _ = _refine_bracket(2, _Point(lower), test_point(center), _Point(upper), 1,
                                     cfg, lambda q, warm: test_point(q))
    assert best.threshold == minimum and sum(row[8] for row in trace) == 1
    assert all(1 < row[3] < upper for row in trace[1:])


def test_refinement_flows_to_saved_ranks_and_ensemble_weights(tmp_path):
    import csv

    dates = ["01-16-2020", "01-20-2020"]
    for date, data in zip(dates, [Y, np.r_[Y, 4, 5, 4, 3]]):
        np.savetxt(tmp_path / ("daily-test-cases-Sample-" + date + ".txt"), data)
    opts = sp.options_SARSsingapore2003().replace(
        flag1=0, caddisease="test", cadregion="Sample", caddate1=dates[0],
        datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 20], calibrationperiod1=16,
        method1=1, dist1=1, B=6, numstartpoints=2, topmodelsx=2)
    kw = dict(options=opts, input_dir=tmp_path, output_dir=tmp_path,
              fit_settings=dict(adaptiveThreshold=True, plotThresholdSensitivity=True, **FIXED),
              plot=False, verbose=False)
    fit, = sp.Run_Fit_subepidemicFramework(1, dates[0], **kw)
    assert len(fit.ranked) == 2 and fit.ranked[0].onset_thr == pytest.approx(7.95625)
    assert fit.screen.refinementProfile.shape == (11, 9)
    image = Path(fit.screen.sensitivityFile)
    assert image.is_file() and image.parent == tmp_path
    raw = image.read_bytes()
    assert raw.startswith(b"\x89PNG")
    for i, member in enumerate(fit.ranked):
        saved = sp.load_mat(member.file)
        assert saved.fitSignature.settings.adaptiveThreshold
        assert saved.fitSignature.settings.refineMaxRounds == 10
        assert "plotThresholdSensitivity" not in saved.fitSignature.settings
        assert member.AICc_best == pytest.approx(fit.RMSES[i, 2])
        assert member.onset_thr == fit.RMSES[i, 1]
    top, ensembles, _, scores = sp.plotForecast_subepidemicFramework(1, dates[0], 4, 1, **kw)
    assert len(top) == 2 and len(ensembles) == 1 and scores.shape == (16, 7)
    assert image.read_bytes() == raw
    with next(tmp_path.glob("ensemble-weights(2)-*.csv")).open() as f:
        weights = list(csv.DictReader(f))
    assert len(weights) == 2
    relative = np.exp(-.5 * (fit.RMSES[:2, 2] - fit.RMSES[0, 2]))
    np.testing.assert_allclose([float(w["weight"]) for w in weights], relative/relative.sum())
    np.testing.assert_allclose([float(w["aicc"]) for w in weights], fit.RMSES[:2, 2])


def test_adaptive_shortlist_matches_two_peak_matlab_fixture(tmp_path):
    # Zero, the first delayed onset and a local minimum all lie outside
    # the six-unit band. The remaining candidates inside the band also enter.
    y = np.array([1., 0, 0, 0, 5, 5, 0, 0, 0] + [4.] * 8)
    ranks, _, _, _, _, s = screen(dict(adaptiveMultiStart=True, enhancedStarts=3), y=y, folder=tmp_path)
    d = s.multiStartDiagnostics
    assert s.refinementProfile.size == 0
    np.testing.assert_array_equal(ranks, s.coarseRMSES)
    assert np.all(d[:-1, 0] == 1) and np.all(np.isnan(d[:-1, -1]))
    assert d[-1, 0] == 2 and d[-1, -1] == 1
    assert np.all(d[:, 7] == d[:, 1]) and np.all(d[:, 8] == 1)
    assert np.all(d[:, 9] == 0)
    expected = {(1, 0), (2, 0), (2, 3.625), (2, 6.25)}
    expected.update(map(tuple, ranks[ranks[:, 2] <= ranks[0, 2] + 6, :2]))
    assert len(d) == len(expected) + 1
    assert set(map(tuple, d[:-1, 1:3])) == expected
    np.testing.assert_array_equal(d[-1, 1:4], ranks[0])
    np.testing.assert_array_equal(loadmat(s.file)["multiStartDiagnostics"], d)


@pytest.mark.parametrize("outcome", ["better", "worse", "failed", "partial", "tie", "onset"])
def test_fresh_starts_and_verification_keep_best_valid_fit(monkeypatch, outcome):
    # Control the optimizer endpoints, scoring each through the real Poisson
    # objective. These three calls are the grid, enhancement and verification.
    from subepipredict import fitting
    batches = []

    def solve(ctx, z0, lb, ub, scale, starts, count, settings, rng):
        batches.append(starts.copy())
        check = len(batches) == 3
        rate = 1.0 if len(batches) == 1 else 2.0
        if check:
            rate = {"better": 3., "worse": 1., "failed": 3., "partial": 3.}.get(outcome, 2.)
        p = z0.copy()
        p[0] = rate
        obj, detail = sp.subepidemicObjective(p, ctx)
        assert detail.success
        info = sp.Struct(success=not (check and outcome == "failed"),
                         nActive=0 if check and outcome == "partial" else 1,
                         lastOnset=1. if check and outcome == "onset" else 0.,
                         exitflag=1, startAgreement=0., gradientInfNorm=0.,
                         polish=sp.Struct(run=False, improved=False),
                         nLocalRuns=len(starts), nConvergedRuns=1, atLowerBound=[], atUpperBound=[])
        return p, obj, info

    monkeypatch.setattr(fitting, "fitSubepidemicModel", solve)
    cfg = dict(adaptiveMultiStart=True, enhancedStarts=4, rLB=0.5, rUB=4.)
    if outcome == "tie":
        result = screen(cfg, n=1)
    else:
        with pytest.warns(sp.SubEpiPredictWarning, match="UnstableOptimization"):
            result = screen(cfg, n=1)
    ranks, params, _, _, p, s = result
    a, b = s.multiStartDiagnostics
    assert len(batches) == 3 and len(batches[1]) == len(batches[2]) == 5
    np.testing.assert_array_equal(batches[1][-1], batches[2][-1])  # deterministic seed
    assert not np.array_equal(batches[1][:-1], batches[2][:-1])
    assert a[9] == 1 and a[4] == b[3] and a[3] == s.coarseRMSES[0, 2]
    assert b[8] == (outcome not in ("failed", "partial"))
    assert b[9] == (outcome == "better") and b[10] == (outcome == "tie")
    assert p[0] == (3. if outcome == "better" else 2.)
    np.testing.assert_array_equal(p, params[0])
    assert ranks[0, 2] == (b[4] if b[9] else b[3])
    np.testing.assert_allclose(ranks[:, 2], s.rankingComponents.sum(1))
