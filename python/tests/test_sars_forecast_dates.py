"""Singapore SARS dates must agree in the fitting snapshot, verification and exported forecasts."""
import numpy as np
import pytest

import subepipredict as sp
from subepipredict.errors import SubEpiPredictError, SubEpiPredictWarning
from subepipredict.io import forecast_dates, getData, readtable


def test_reject_start_dated_snapshot_and_preserve_trimmed_offset():
    first = [2003, 2, 25]
    with pytest.raises(SubEpiPredictError, match="SnapshotDateMismatch"):
        forecast_dates(first, 0, 1, 70, 4, "02-25-2003")
    with pytest.raises(SubEpiPredictError, match="SnapshotDateMismatch"):
        getData(0, "daily", "SARS", "cases", "Singapore", 1, first, first, [2003, 2, 26], 1, 4)
    dates = forecast_dates(first, 16, 1, 40, 4, "04-21-2003")
    assert dates[-5:].tolist() == [sp.datenum(2003, 4, d) for d in range(21, 26)]


@pytest.mark.slow
@pytest.mark.parametrize("stamp,month,days,truth", [
    ("04-21-2003", 4, [22, 23, 24, 25], [2, 1, 1, 1]),
    ("05-05-2003", 5, [6, 7, 8, 9], None),
])
def test_ranked_and_ensemble_sars_exports(tmp_path, stamp, month, days, truth):
    opts = sp.options_SARSsingapore2003().replace(flag1=3, onset_fixed=1, method1=0, dist1=0,
                                                 numstartpoints=2, B=5)
    kw = dict(options=opts, output_dir=tmp_path, plot=False, verbose=False)
    sp.Run_Fit_subepidemicFramework(1, stamp, **kw)
    if truth is None:
        with pytest.warns(SubEpiPredictWarning, match="NoForecastObservations"):
            scores = sp.plotForecast_subepidemicFramework(1, stamp, 4, -1, **kw)
        assert not any(s.size for s in scores)
        assert not list(tmp_path.glob("performance-forecasting-*.csv"))
    else:
        ranked, ensembles, baseline, by_horizon = sp.plotForecast_subepidemicFramework(1, stamp, 4, -1, **kw)
        assert len(ranked) == 2 and len(ensembles) == 1 and baseline.size
        assert set(by_horizon[:, 0]) == {0, 1, 2, 102}
    for prefix in ("ranked(1)", "ranked(2)", "Ensemble(2)"):
        path, = tmp_path.glob(prefix + "-*.csv")
        names, rows = readtable(path)
        target = rows[-4:]
        assert target[:, :3].tolist() == [[2003, month, d] for d in days]
        observed = target[:, names.index("data")]
        if truth is None:
            assert np.isnan(observed).all()
        else:
            np.testing.assert_array_equal(observed, truth)
        assert np.isfinite(target[:, names.index("point_forecast")]).all()
