"""A missing outcome invalidates a prefix, but later observed leads remain scorable."""

import numpy as np
import pytest

import subepipredict as sp
from subepipredict.io import readtable


def test_lead_only_summary_pairs_the_baseline_by_date():
    # Both origins lack an earlier observation. Only the first has a baseline.
    # Rows are date, model, lead, five through-lead scores, direct WIS and coverage.
    missing = [np.nan] * 5
    scores = np.array([
        [17, 1, 3, *missing, 8, 0],
        [10, 0, 3, *missing, 4, 100],
        [10, 1, 3, *missing, 2, 100],
        [17, 1, 2, *missing, np.nan, np.nan],
    ])
    summary, columns = sp.subepidemicRollingSummary(scores, 3)
    assert columns[13:] == ["dates_WIS_at_lead", "dates_WIS_relative_at_lead", "dates_coverage95_at_lead"]
    assert summary[:, 1].tolist() == [3, 3]
    row = summary[summary[:, 0] == 1][0]
    assert row[2] == 0 and np.isnan(row[3:10]).all()
    np.testing.assert_allclose(row[10:], [5, 2 / 4, 50, 2, 1, 2])


@pytest.mark.slow
def test_rolling_keeps_the_miss_after_an_unobserved_lead(tmp_path):
    # Complete fits on Jan 20 and 23. Jan 25 is pending, Jan 26 is a large miss.
    counts = [2, 3, 3, 5, 8, 10, 12, 15, 19, 24, 22, 20, 18, 16, 12, 8, 5, 3, 3, 2, 2, 2, 2, 2, np.nan, 100]
    np.savetxt(tmp_path / "daily-demo-cases-test-01-26-2020.txt", counts)
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="test", DT=1,
        datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 26], caddate1="01-20-2020",
        smoothfactor1=1, calibrationperiod1=20, method1=0, dist1=0, flag1=sp.LM,
        npatches_fixed=1, numstartpoints=2, B=6,
    )
    out = tmp_path / "output"
    result = sp.subepidemicRollingForecast(
        ["01-20-2020", "01-23-2020"], 3, 1, -1, options=opts,
        fit_settings=dict(useParallel=False, rngSeed=1),
        input_dir=str(tmp_path), output_dir=str(out), plot=False, quiet=True,
    )
    assert result.status[:, 4].tolist() == [1, 1], result.notes

    # Use the original single-origin scores, independent of the rolling collector.
    files = sorted(out.glob("performance-forecasting-byHorizon-*.csv"))
    assert len(files) == 2
    names, first = readtable(files[0])
    _, second = readtable(files[1])
    issued = np.vstack([first, second])
    at_lead = issued[:, [names.index("WIS_at_lead"), names.index("coverage95_pct_at_lead")]]
    model = at_lead[(issued[:, 0] == 1) & (issued[:, 1] == 3)]
    baseline = at_lead[(issued[:, 0] == 0) & (issued[:, 1] == 3)]
    assert model[:, 1].tolist() == [100, 0]
    row = result.summary[(result.summary[:, 0] == 1) & (result.summary[:, 1] == 3)][0]
    np.testing.assert_allclose(row[10:13], [model[:, 0].mean(), model[:, 0].sum() / baseline[:, 0].sum(), 50])
    np.testing.assert_array_equal(row[13:], [2, 2, 2])

    # Only the first origin contributes to the scores through lead 3.
    complete = first[(first[:, 0] == 1) & (first[:, 1] == 3)][0]
    assert row[2] == 1
    np.testing.assert_allclose(row[3:6], complete[[2, 4, 5]])
    np.testing.assert_allclose(result.scores[:, 8:], at_lead)
    header, scores = readtable(result.scoresFile)
    assert header[-2:] == ["WIS_at_lead", "coverage95_pct_at_lead"]
    np.testing.assert_allclose(scores[:, -2:], at_lead)
    np.testing.assert_allclose(readtable(result.summaryFile)[1], result.summary)
