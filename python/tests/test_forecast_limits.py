"""The visible forecast must include observations even when the interval misses them."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

import subepipredict as sp
from subepipredict.forecast import _interval_panel


@pytest.mark.parametrize("history,upper,targets,limits", [
    ([2, 15], 5, (), (0, 18)),                          # unscored, calibration peak
    ([1, 3], 10, [np.nan, np.nan], (0, 12)),            # no finite follow-up
    ([1, 3], 10, [-5, 100], (-6, 120)),                 # negative correction
    ([1, 3], 10, [-np.inf, np.inf], (0, 12)),           # ignore nonfinite values
    ([0, 0], 0, (), (0, 1)),                            # no singular limits
])
def test_interval_panel_limits(history, upper, targets, limits):
    _, ax = plt.subplots()
    data = np.column_stack((np.arange(2), history))
    ub = np.full(4, upper)
    _interval_panel(ax, np.arange(4), np.zeros(4), ub, ub / 2, data, 1, 12, targets=targets)
    np.testing.assert_allclose(ax.get_ylim(), limits)


@pytest.mark.slow
def test_ranked_and_ensemble_show_miss_after_missing_lead(tmp_path):
    history = [2, 3, 3, 5, 8, 10, 12, 15, 19, 24, 22, 20, 18, 16, 12, 8, 5, 3, 3, 2, 2, 2, 2]
    np.savetxt(tmp_path / "daily-demo-cases-test-01-23-2020.txt", history)
    np.savetxt(tmp_path / "daily-demo-cases-test-01-26-2020.txt", history + [2, np.nan, 100])
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="test", DT=1,
        datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 26], caddate1="01-23-2020",
        smoothfactor1=1, calibrationperiod1=20, method1=0, dist1=0, flag1=sp.GGM,
        npatches_fixed=2, topmodelsx=2, numstartpoints=2, B=4,
    )
    settings = dict(useParallel=False, rngSeed=1, adaptiveMultiStart=False, adaptiveThreshold=False,
                    rLB=2, rUB=2, pLB=0, pUB=0)
    run = dict(options=opts, fit_settings=settings, input_dir=tmp_path, output_dir=tmp_path / "out", verbose=False)
    sp.Run_Fit_subepidemicFramework(**run, plot=False)
    forecast = dict(run, forecastingperiod_pass=3, weight_type1_pass=-1, include_lead_scores=True)
    reference = sp.plotForecast_subepidemicFramework(**forecast, plot=False)
    plotted = sp.plotForecast_subepidemicFramework(**forecast, plot=True)
    for result, expected in zip(plotted, reference):
        np.testing.assert_allclose(result, expected, equal_nan=True)
    leads = plotted[3]
    misses = leads[(leads[:, 0] > 0) & (leads[:, 1] == 3)]
    assert set(misses[:, 0]) == {1, 2, 102}
    assert np.all(misses[:, 7] > 0) and np.all(misses[:, 8] == 0)
    for number, panels in [(11, 2), (500, 1)]:
        axes = plt.figure(number).axes
        assert len(axes) == panels
        for ax in axes:
            assert ax.get_ylim()[1] >= 120
            assert any(line.get_ydata()[-1] == 100 for line in ax.lines)
