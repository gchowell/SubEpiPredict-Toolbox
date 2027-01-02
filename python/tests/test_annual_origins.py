"""Annual observations become available on their anniversary, never on January 1 by default."""

from pathlib import Path
import shutil

import numpy as np
import pytest

import subepipredict as sp
from subepipredict.io import check_snapshot, forecast_dates, getData, snapshot_rows
from subepipredict.utils import datenum, datevec


@pytest.fixture
def annual_snapshots(tmp_path, input_dir):
    name = "yearly-copd-deaths-CHATHAM-12-31-2020.txt"
    shutil.copyfile(Path(input_dir) / name, tmp_path / name)


FIRST = [2000, 12, 31]
LATEST = [2020, 12, 31]


@pytest.mark.parametrize("bad", ["01-01-2019", "12-30-2019", datenum(2019, 1, 1), datenum(2019, 12, 31) - 0.25])
def test_annual_batch_rejected_before_any_snapshot(tmp_path, bad, annual_snapshots):
    # A valid date sorted before the invalid one must not leave an input or fit file.
    with pytest.raises(sp.SubEpiPredictError, match="RollingInput"):
        sp.subepidemicRollingForecast(["12-31-2018", bad], 1, 1, -1, options=sp.options_copd(),
                                     input_dir=tmp_path, output_dir=tmp_path / "output", plot=False)
    assert [p.name for p in tmp_path.glob("yearly*.txt")] == ["yearly-copd-deaths-CHATHAM-12-31-2020.txt"]
    assert not list(tmp_path.rglob("*.mat"))


def test_one_origin_one_target(tmp_path, annual_snapshots):
    opts = sp.options_copd().replace(flag1=sp.GGM, npatches_fixed=1, numstartpoints=1, B=2)
    settings = dict(useParallel=False, rngSeed=1, rLB=100, rUB=100, pLB=0, pUB=0, enhancedStarts=1)
    result = sp.subepidemicRollingForecast(
        ["12-31-2019", datenum(2019, 12, 31)], 1, 1, -1, options=opts, fit_settings=settings,
        input_dir=tmp_path, output_dir=tmp_path / "output", plot=False, quiet=True,
    )
    assert result.status.shape[0] == 1 and result.status[0, 4] == 1, result.notes
    y = np.loadtxt(tmp_path / "yearly-copd-deaths-CHATHAM-12-31-2019.txt")
    assert y.size == 20 and y[-1] == 144
    truth = getData(0, "yearly", "copd", "deaths", "CHATHAM", 365, FIRST, LATEST, [2019, 12, 31], 1, 1)
    np.testing.assert_array_equal(truth, [146])


def test_off_grid_direct_fit_lookup_and_issuance(tmp_path):
    opts = sp.options_copd()
    np.savetxt(tmp_path / "yearly-copd-deaths-CHATHAM-01-01-2019.txt", np.arange(20))
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch.*12-31-2019"):
        sp.Run_Fit_subepidemicFramework(1, "01-01-2019", options=opts, input_dir=tmp_path,
                                       output_dir=tmp_path / "out", plot=False, verbose=False)
    with pytest.raises(sp.SubEpiPredictError, match="TargetDate"):
        getData(0, "yearly", "copd", "deaths", "CHATHAM", 365, FIRST, LATEST, [2019, 1, 1], 1, 1)
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch"):
        forecast_dates(FIRST, 3, 365, 17, 1, "01-01-2019")
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch"):
        check_snapshot(FIRST, datenum(2019, 12, 31), 365, 21)
    assert not list(tmp_path.rglob("*.mat"))


def test_annual_leap_day_anchor_and_publication_lag():
    start = [2020, 2, 29]
    dates = forecast_dates(start, 2, 365, 2, 2, "02-28-2023")
    assert [datevec(d) for d in dates] == [[2022, 2, 28], [2023, 2, 28], [2024, 2, 29], [2025, 2, 28]]
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch.*02-29-2024"):
        forecast_dates(start, 0, 365, 5, 1, "02-28-2024")
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch"):
        forecast_dates([2020, 3, 1], 0, 365, 2, 1, "02-29-2021")
    assert snapshot_rows(FIRST, datenum(2019, 1, 1), 365) == 19
    check_snapshot(FIRST, datenum(2019, 1, 1), 365, 19, allow_lag=True)
    with pytest.raises(sp.SubEpiPredictError, match="SnapshotDateMismatch"):
        check_snapshot(FIRST, datenum(2019, 1, 1), 365, 20, allow_lag=True)
