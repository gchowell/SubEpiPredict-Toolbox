"""Review regressions for the conditional negative binomial and constrained AICc."""

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.special import gammaln
from scipy.stats import nbinom

import subepipredict as sp


def test_nb_screen_and_bootstrap_condition_on_the_initial_count():
    y = np.array([10, 2, 18, 4, 16, 2, 18, 5, 15, 5])
    # GGM with p=0 and r=10 gives a constant expected daily count of 10.
    bounds = dict(rLB=10, rUB=10, pLB=0, pUB=0)
    rows = np.arange(1, y.size + 1)
    data = np.column_stack((rows - 1, y))
    common = dict(method1=3, dist1=3, onset_fixed=1, smoothfactor1=1,
                  fit_settings=bounds, plot=False, verbose=False)
    ranked, params, _, _, _, info = sp.fittingModifiedLogisticFunctionPatchABC(
        "counts.txt", data, 1, rows, 3, 0, 2, npatches_fixed=1,
        calibrationperiod1=y.size, save=False, **common,
    )

    def nll(alpha, counts):
        return -nbinom.logpmf(counts, 10 / alpha, 1 / (1 + alpha)).sum()

    def optimum(counts):
        return minimize_scalar(nll, args=(counts,), bounds=(0.0001, 100), method="bounded").x

    alpha = params[0, 4]
    assert optimum(y) == pytest.approx(4.19433, abs=2e-5)
    assert alpha == pytest.approx(optimum(y[1:]), abs=3e-5)
    assert alpha == pytest.approx(4.82287, abs=3e-5)
    # Only alpha is estimated. n_eff=9 and k=1 give this penalty.
    fit_term, penalty = info.rankingComponents[0]
    assert fit_term == pytest.approx(2 * nll(alpha, y[1:]), abs=1e-8)
    assert penalty == pytest.approx(2 + 4 / 7)
    assert ranked[0, 2] == pytest.approx(fit_term + penalty)

    out = sp.fittingModifiedLogisticFunctionPatchMultiple(
        ranked, params, data, 1, rows, 3, 0, 2, 1, **common,
    )
    estimates, curves, diag = out[0], out[3], out[-1]
    assert np.all(diag.success) and np.all(curves[0] == y[0])
    for replicate, alpha_b, fval in zip(curves.T, estimates[:, 4], diag.fval):
        counts = replicate[1:]
        assert alpha_b == pytest.approx(optimum(counts), rel=3e-5, abs=3e-5)
        assert fval + gammaln(counts + 1).sum() == pytest.approx(nll(alpha_b, counts), abs=1e-7)


def test_logistic_and_fixed_p_glm_have_the_same_ranked_score(tmp_path):
    scores, vectors = [], []
    for flag in (3, 1):
        opts = sp.options().replace(npatches_fixed=1, numstartpoints=3, B=2, flag1=flag,
                                    smoothfactor1=1, method1=0, dist1=0, calibrationperiod1=30)
        fit = sp.Run_Fit_subepidemicFramework(
            52, "04-20-2020", options=opts, fit_settings=dict(rLB=.01, rUB=10, pLB=1, pUB=1),
            output_dir=str(tmp_path / str(flag)), plot=False, verbose=False,
        )[0]
        scores.append(fit.RMSES[0, 2])
        vectors.append(fit.ranked[0].P0)
    np.testing.assert_allclose(vectors[0], vectors[1], rtol=1e-6)
    assert scores[0] == pytest.approx(scores[1], abs=1e-7)
    assert scores[0] == pytest.approx(456.59474, abs=1e-4)


def test_short_constrained_model_passes_aicc_screen(tmp_path):
    # Four observations, one fixed growth curve, only Gaussian variance estimated.
    opts = sp.options().replace(npatches_fixed=1, numstartpoints=1, B=2, flag1=1,
                                smoothfactor1=1, method1=0, dist1=0, calibrationperiod1=4)
    fit = sp.Run_Fit_subepidemicFramework(
        52, "04-20-2020", options=opts, fit_settings=dict(rLB=.2, rUB=.2, pLB=1, pUB=1, KLB=20000, KUB=20000),
        output_dir=str(tmp_path), plot=False, verbose=False,
    )[0]
    assert np.isfinite(fit.RMSES[0, 2])


def test_patch_specific_bounds_count_only_free_model_and_dispersion_parameters():
    # Two generalized Richards components with p fixed only for the first.
    mask = np.array([1, 1, 0, 1, 1, 1, 1, 1, 1, 1], dtype=bool)
    assert sp.get_nparams(5, 5, 2, 2, 1, 0, mask) == 10  # 7 growth + alpha,d + threshold
    mask[-1] = False
    assert sp.get_nparams(5, 5, 2, 2, 1, 1, mask) == 8
    mask[:] = False
    assert sp.get_nparams(1, 1, 2, 2, 1, 1, mask) == 0
