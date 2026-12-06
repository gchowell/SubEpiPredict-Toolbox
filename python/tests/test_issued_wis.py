"""Shared regression for WIS computed from the predictive quantiles issued on disk."""
import numpy as np

from subepipredict.scores import computeQuantiles as quantiles, computeWIS as score


def test_issued_wis_and_distinct_leads():
    data = np.array([[0, 0], [1, 0], [2, 1]], dtype=float)
    draws = np.array([[-3, -2, -1, 0, 1], [-3, -2, -1, 0, 1], [0, 0, 0, 0, 0]], dtype=float)
    cal = data[:1]
    _, issued, levels = quantiles(cal, draws, 2)
    calibration, through = score(cal, data, draws, 2)[:2]
    assert issued[0, 11] == 0
    # Independent WIS definition using eleven central interval scores and the issued median.
    y = data[1:, 1, None]
    alpha = 2 * levels[:11]
    lower, upper = issued[:, :11], issued[:, :11:-1]
    intervals = upper - lower + 2 / alpha * (np.maximum(lower-y, 0) + np.maximum(y-upper, 0))
    oracle = (0.5 * abs(y[:, 0]-issued[:, 11]) + np.sum(alpha/2 * intervals, axis=1)) / 11.5
    np.testing.assert_allclose(oracle, [0.04, 1.0], atol=1e-14, rtol=0)
    np.testing.assert_allclose(calibration, 0.04, atol=1e-14, rtol=0)
    np.testing.assert_allclose(through[:, 1], np.cumsum(oracle) / [1, 2], atol=1e-14, rtol=0)


def test_weighted_ensemble_scores_the_issued_quantiles():
    data = np.array([[0., 0.], [1., 0.]])
    draws = np.tile([-4., -2., -1., 3., 8.], (2, 1))
    weights = np.array([0.4, 0.2, 0.2, 0.1, 0.1])
    _, issued, levels = quantiles(data[:1], draws, 1, weights)
    expected = 2 * np.mean((1 - levels) * issued[0])
    assert issued[0, 11] == 0 and issued[0, -1] > 0
    np.testing.assert_allclose(score(data[:1], data, draws, 1, weights)[1][0, 1], expected)


def test_clip_after_quantile_interpolation():
    data = np.array([[0., 0.], [1., 0.]])
    draws = np.tile([-4., -2., -1., 3., 8.], (2, 1))
    _, issued, levels = quantiles(data[:1], draws, 1)
    np.testing.assert_allclose(issued[0, np.isclose(levels, 0.60)], 1.0)
    expected = 2 * np.mean((1 - levels) * issued[0])
    np.testing.assert_allclose(score(data[:1], data, draws, 1)[1][0, 1], expected)
