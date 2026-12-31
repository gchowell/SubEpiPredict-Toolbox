"""Check each bootstrap objective against the unmodified simulated series."""

import numpy as np
import pytest

import subepipredict as sp


@pytest.mark.parametrize("method,span,raw_counts,applied", [
    (0, 7, True, 7), (6, 7, True, 7), (0, 1, True, 1), (6, 1, True, 1),
    (1, 7, True, 1), (1, 7, False, 7), (3, 7, True, 1), (3, 7, False, 7),
    (4, 7, True, 1), (4, 7, False, 7), (5, 7, True, 1), (5, 7, False, 7),
])
def test_refit_uses_screen_smoothing(method, span, raw_counts, applied):
    # For p=0, every increment after the first equals r. Least squares
    # estimates the mean of those observations and LAD estimates the median.
    y = np.array([4, 11, 3, 17, 5, 13, 4, 12, 15, 9, 6, 11])
    rows = np.arange(1, len(y) + 1)
    data = np.column_stack((rows - 1, y))
    settings = dict(pLB=0, pUB=0, rLB=1, rUB=30)
    if not raw_counts:
        settings.update(countLikelihoodOnRawData=False)
    if method in (3, 4, 5):
        settings.update(rLB=10, rUB=10)
    common = dict(method1=method, dist1=method, onset_fixed=0, smoothfactor1=span,
                  fit_settings=settings, plot=False, verbose=False)
    ranked, params, *_ = sp.fittingModifiedLogisticFunctionPatchABC(
        "smoothing.txt", data, 1, rows, 3, 0, 1, npatches_fixed=1,
        calibrationperiod1=len(y), save=False, rng=10, **common,
    )
    result = sp.fittingModifiedLogisticFunctionPatchMultiple(
        ranked, params, data, 1, rows, 3, 0, 1, 1, rng=17, **common,
    )
    estimates, _, _, curves, fit, _, _, _, scale, d, diag = result
    assert np.all(diag.success) and not np.any(diag.usedFallback)
    assert np.all(curves[0] == y[0]) and fit[0] == y[0]
    first = sp.AddPoissonError(np.cumsum(fit), 1, method, scale, d, rng=17)
    np.testing.assert_array_equal(curves[:, :1], first)

    for raw, params_b, actual in zip(curves.T, estimates, diag.fval):
        target = raw
        if applied == 7:
            # Truncate at either end independently of the production helper.
            target = np.array([raw[max(0, i - 3):i + 4].mean() for i in range(len(raw))])
        rate = params_b[0]
        fitted = np.r_[y[0], np.full(len(y) - 1, rate)]
        if method == 0:
            assert rate == pytest.approx(target[1:].mean(), abs=1e-4)
            expected = np.sum((target - fitted)**2)
        elif method == 6:
            assert rate == pytest.approx(np.median(target[1:]), abs=1e-4)
            expected = np.sum(np.abs(target - fitted))
        elif method == 1:
            assert rate == pytest.approx(target[1:].mean(), abs=1e-4)
            expected = np.sum(fitted - target * np.log(fitted))
        else:
            expected = sp.subepidemicNegativeBinomialNLL(
                target[1:], fitted[1:], params_b[4], params_b[5], method,
            )
        assert actual == pytest.approx(expected, rel=1e-8, abs=1e-8)
