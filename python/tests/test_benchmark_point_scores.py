from pathlib import Path

import numpy as np
import pytest

from subepipredict import benchmark_point_scores


EXAMPLE = Path(__file__).resolve().parents[2] / "docs" / "point-benchmark"


def test_cross_toolbox_benchmark():
    files = [EXAMPLE / "time-forecast.csv", EXAMPLE / "calendar-forecast.csv"]
    result = benchmark_point_scores(EXAMPLE / "truth.csv", files, [2, 1])
    assert result["files"] == files
    assert result["n_targets"] == 3
    np.testing.assert_array_equal(result["used"], [True, False, True, False, False, True])
    np.testing.assert_array_equal(result["observed"][result["used"]], [0, 12, 9])
    np.testing.assert_array_equal(result["predictive_median"][result["used"]],
                                  [[1, 0], [9, 14], [14, 8]])
    np.testing.assert_allclose(result["benchmark_mae"], [3, 1])
    np.testing.assert_allclose(result["benchmark_mse"], [35/3, 5/3])


@pytest.mark.parametrize("key", ["year", "target_id", "time"])
def test_calibration_is_excluded_and_truth_is_authoritative(tmp_path, key):
    truth = tmp_path / "truth.csv"
    forecast = tmp_path / "forecast.csv"
    truth.write_text(f"{key},data\n2020,1\n2021,4\n")
    forecast.write_text(f"{key},data,predictive_median,point_forecast\n"
                        "2020,100,100,100\n2021,200,2,99\n")
    result = benchmark_point_scores(truth, [forecast], [1])
    assert result["used"].tolist() == [False, True]
    assert result["benchmark_mae"].tolist() == [2]
    assert result["benchmark_mse"].tolist() == [4]


@pytest.mark.parametrize(("truth_text", "forecast_text", "counts", "message"), [
    ("time,data\n1,2\n", "time,point_forecast\n1,2\n", [0], "predictive_median"),
    ("time,data\n1,2\n1,3\n", "time,predictive_median\n1,2\n", [0], "Duplicate"),
    ("time,data\n1,2\n", "time,predictive_median\n1,2\n1,3\n", [0], "Duplicate"),
    ("time,data\n1,2\n", "time,predictive_median\n2,2\n", [0], "No shared held-out"),
    ("time,data\n1,2\n", "time,predictive_median\n1,2\n", [2], "calibration"),
    ("time,data\n1,2\n", "time,predictive_median\n1,2\n", [], "calibration"),
    ("year,month,day,data\n2020,1,1,2\n", "month,day,predictive_median\n1,1,2\n",
     [0], "No shared target key"),
])
def test_benchmark_rejects_ambiguous_inputs(tmp_path, truth_text, forecast_text, counts, message):
    truth, forecast = tmp_path / "truth.csv", tmp_path / "forecast.csv"
    truth.write_text(truth_text)
    forecast.write_text(forecast_text)
    with pytest.raises(ValueError, match=message):
        benchmark_point_scores(truth, [forecast], counts)
