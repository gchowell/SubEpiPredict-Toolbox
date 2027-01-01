"""Regression checks for fitting and reusing an entire rolling forecast origin."""

import numpy as np
import pytest

import subepipredict as sp
from subepipredict import runners

pytestmark = pytest.mark.slow

ORIGIN = "01-20-2020"
HISTORY = [2, 3, 3, 5, 8, 10, 12, 15, 19, 24, 22, 20, 18, 16, 12, 8, 5, 3, 3, 2]
SHORT = [0] * 12 + list(range(1, 9))
MARKER = "complete-ensem-*.mat"
SCREEN = "ABC-ensem-*.mat"
FIRST = "modified*-rank-1.mat"
SECOND = "modified*-rank-2.mat"


def snapshots(folder, history=HISTORY):
    np.savetxt(folder / "daily-demo-cases-test-01-20-2020.txt", history, fmt="%d")
    np.savetxt(folder / "daily-demo-cases-test-01-23-2020.txt", history + [2, 2, 2], fmt="%d")


@pytest.fixture
def case(tmp_path):
    snapshots(tmp_path)
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="test",
        DT=1, datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 23], caddate1=ORIGIN,
        smoothfactor1=1, calibrationperiod1=20, method1=0, dist1=0, flag1=sp.LM,
        npatches_fixed=2, onset_fixed=1, topmodelsx=2, numstartpoints=1, B=2,
    )
    return dict(options=opts, fit_settings=dict(useParallel=False, rngSeed=1, enhancedStarts=1),
                input_dir=tmp_path, output_dir=tmp_path / "output", plot=False)


def file_for(case, pattern):
    path, = case["output_dir"].glob(pattern)
    return path


def roll(case, expected_fit=1, refit=False):
    result = sp.subepidemicRollingForecast([ORIGIN], 3, 1, -1, quiet=True, refit=refit, **case)
    assert result.status[0, 3:5].tolist() == [expected_fit, 1], result.notes
    assert len(result.scores) == 12  # baseline, two ranks and ensemble at three leads
    return result.scores


def reject_forecast(case):
    with pytest.raises(sp.SubEpiPredictError, match="IncompleteFit"):
        sp.plotForecast_subepidemicFramework(1, ORIGIN, 3, -1, verbose=False, **case)


def test_fit_status_for_each_requested_area(case):
    np.savetxt(case["input_dir"] / "daily-demo-cases-test-01-20-2020.txt",
               np.column_stack([SHORT, np.zeros_like(HISTORY), HISTORY]), fmt="%d")
    results = sp.Run_Fit_subepidemicFramework([1, 2, 3], ORIGIN, verbose=False, **case)
    assert [r.outbreakx for r in results] == [3]
    skipped, empty, fitted = results.statuses
    assert skipped.area == 1 and not skipped.success and skipped.reason
    assert empty.area == 2 and not empty.success and empty.reason
    assert fitted.area == 3 and fitted.success and fitted.runId
    assert sp.load_mat(file_for(case, FIRST)).fitRunId == fitted.runId


def test_skipped_forced_refit_cannot_score_the_old_run(case):
    roll(case)
    snapshots(case["input_dir"], SHORT)
    with pytest.warns(sp.SubEpiPredictWarning, match="AreaSkipped"):
        result = sp.subepidemicRollingForecast([ORIGIN], 3, 1, -1, quiet=True, refit=True, **case)
    assert result.status[0, 3:5].tolist() == [0, 0], result.notes
    assert "skip" in result.notes[0].lower()
    assert not result.scores.size and not result.summary.size
    assert not result.scoresFile and not result.summaryFile
    snapshots(case["input_dir"])  # Even restoring the old input must not revive its marker.
    reject_forecast(case)


def test_future_updates_rescore_the_same_fit(case):
    original = roll(case)
    fit = sp.load_mat(file_for(case, FIRST))
    np.testing.assert_array_equal(roll(case, expected_fit=2), original)
    case["options"] = case["options"].replace(datevecend1=[2020, 1, 24])
    np.savetxt(case["input_dir"] / "daily-demo-cases-test-01-24-2020.txt",
               HISTORY + [100, 2, 2, 4], fmt="%d")
    rescored = roll(case, expected_fit=2)
    assert sp.load_mat(file_for(case, FIRST)).fitRunId == fit.fitRunId
    assert not np.allclose(original[:, 6], rescored[:, 6], equal_nan=True)  # WIS against new observations


def test_enhanced_start_budget_is_part_of_the_saved_fit(case):
    roll(case)
    original = sp.load_mat(file_for(case, FIRST))
    assert original.fitSignature.settings.adaptiveMultiStart
    case["fit_settings"]["enhancedStarts"] = 2
    roll(case)
    updated = sp.load_mat(file_for(case, FIRST))
    assert updated.fitRunId != original.fitRunId
    assert updated.fitSignature.settings.enhancedStarts == 2
    roll(case, expected_fit=2)


def test_calibration_corrections_require_refitting(case):
    roll(case)
    fit = sp.load_mat(file_for(case, FIRST))
    revised = HISTORY.copy()
    revised[-2], revised[-1] = revised[-1], revised[-2]  # Same length, sum and filename.
    snapshots(case["input_dir"], revised)
    reject_forecast(case)
    refreshed = roll(case)
    updated = sp.load_mat(file_for(case, FIRST))
    assert updated.calibrationFingerprint != fit.calibrationFingerprint
    np.testing.assert_array_equal(updated.data1[:, 1], revised)
    np.testing.assert_allclose(roll(case, refit=True), refreshed)


def test_cumulative_data_include_one_preceding_total(case):
    case["options"] = case["options"].replace(cumulative1=1, calibrationperiod1=18)
    totals = np.cumsum(HISTORY + [2, 2, 2])
    origin = case["input_dir"] / "cumulative-daily-demo-cases-test-01-20-2020.txt"
    np.savetxt(case["input_dir"] / "cumulative-daily-demo-cases-test-01-23-2020.txt", totals)
    np.savetxt(origin, totals[:20])
    original = roll(case)
    totals[0] -= 1  # Outside the retained differences.
    np.savetxt(origin, totals[:20])
    np.testing.assert_allclose(roll(case, expected_fit=2), original)
    totals[1] -= 1  # Changes the first fitted incidence on day 3.
    np.savetxt(origin, totals[:20])
    roll(case)
    assert sp.load_mat(file_for(case, FIRST)).data1[0, 1] == HISTORY[2] + 1


def test_forecast_ignores_extra_rank_from_older_fit(case):
    roll(case)
    smaller = dict(case, options=case["options"].replace(topmodelsx=1))
    sp.Run_Fit_subepidemicFramework(1, ORIGIN, verbose=False, **smaller)
    ranked, ensembles, _, _ = sp.plotForecast_subepidemicFramework(1, ORIGIN, 3, -1, verbose=False, **case)
    assert len(ranked) == 1 and not ensembles.size


@pytest.mark.parametrize("pattern", [SECOND, SCREEN])
def test_mixed_files_rejected_even_with_identical_seed_and_history(case, pattern):
    roll(case)
    target = file_for(case, pattern)
    old = target.read_bytes()
    first_id = sp.load_mat(target).fitRunId
    clean = roll(case, refit=True)
    assert sp.load_mat(target).fitRunId != first_id
    target.write_bytes(old)
    reject_forecast(case)
    np.testing.assert_allclose(roll(case), clean)
    files = [sp.load_mat(file_for(case, p)) for p in (FIRST, SECOND, SCREEN)]
    assert len({f.fitRunId for f in files}) == 1
    assert len({f.calibrationFingerprint for f in files}) == 1


@pytest.mark.parametrize("pattern,damage", [
    (MARKER, "remove"), (MARKER, "truncate"), (FIRST, "truncate"), (SECOND, "remove"),
])
def test_partial_or_corrupt_run_is_rebuilt(case, pattern, damage):
    original = roll(case)
    target = file_for(case, pattern)
    if damage == "remove":
        target.unlink()
    else:
        target.write_bytes(target.read_bytes()[:20])
    reject_forecast(case)
    np.testing.assert_allclose(roll(case), original)
    np.testing.assert_allclose(roll(case, expected_fit=2), original)


def test_interruption_before_second_bootstrap_leaves_no_completion(case, monkeypatch):
    original = roll(case)
    bootstrap = runners.fittingModifiedLogisticFunctionPatchMultiple
    calls = 0

    def interrupt(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise RuntimeError("simulated interruption")
        return bootstrap(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(runners, "fittingModifiedLogisticFunctionPatchMultiple", interrupt)
        with pytest.raises(RuntimeError, match="simulated interruption"):
            sp.Run_Fit_subepidemicFramework(1, ORIGIN, verbose=False, **case)
    assert not list(case["output_dir"].glob(MARKER))
    reject_forecast(case)
    np.testing.assert_allclose(roll(case), original)
