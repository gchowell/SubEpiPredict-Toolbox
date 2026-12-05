"""AICc, the number of parameters, and the error structures."""

import math

import numpy as np
import pytest
from conftest import identifier_of
from scipy import special, stats

import subepipredict as sp
from subepipredict import SubEpiPredictError, SubEpiPredictWarning

# ---- number of parameters and AICc --------------------------------------------


@pytest.mark.parametrize("flag1, per", [(0, 2), (1, 3), (2, 4), (3, 2), (4, 3), (5, 2)])
def test_parameters_per_sub_epidemic(flag1, per):
    assert sp.get_nparams(1, 1, 1, flag1, 1, 0) == per
    assert sp.get_nparams(1, 1, 3, flag1, 1, 1) == 3 * per  # synchronous: no threshold
    assert sp.get_nparams(1, 1, 3, flag1, 1, 0) == 3 * per + 1  # asynchronous: one threshold
    assert sp.get_nparams(1, 1, 1, flag1, 0, 0) == per + 1  # initial value estimated


@pytest.mark.parametrize("method1, dist1, extra", [(0, 0, 1), (0, 1, 1), (0, 2, 1), (1, 1, 0), (3, 3, 1), (4, 4, 1),
                                                   (5, 5, 2), (6, 6, 1)])  # fmt: skip
def test_parameters_of_the_error_structure(method1, dist1, extra):
    assert sp.get_nparams(method1, dist1, 2, 1, 1, 0) == 7 + extra


@pytest.mark.parametrize("flag1", [0, 1, 2, 3, 4, 5])
@pytest.mark.parametrize("npatches, onset_fixed", [(1, 0), (2, 0), (3, 1)])
def test_least_squares_counts_the_variance_whatever_dist1_is(flag1, npatches, onset_fixed):
    # dist1 only selects the noise of the bootstrap; the fit and its AICc are the same.
    counts = [sp.get_nparams(0, dist1, npatches, flag1, 1, onset_fixed) for dist1 in (0, 1, 2)]
    assert counts[0] == counts[1] == counts[2]
    assert counts[0] == sp.get_nparams(1, 1, npatches, flag1, 1, onset_fixed) + 1  # Poisson + the variance
    results = [sp.getAICc(0, dist1, npatches, flag1, 1, 1234.5, 60, onset_fixed) for dist1 in (0, 1, 2)]
    assert results[0] == results[1] == results[2]
    k = counts[0]
    assert results[0][0] == pytest.approx(
        59 * math.log(1234.5 / 59) + 59 * math.log(2 * math.pi) + 59 + 2 * k + 2 * k * (k + 1) / (59 - k - 1)
    )


# ---- AICc: -2 log L of the points after the first one, plus the penalty -------------
# Every expected value comes from scipy.stats, not from the formulas of the package.

Y = np.array([12.0, 15, 22, 31, 47, 60, 84, 95, 120, 133, 140, 151, 149, 160, 138, 122, 101, 90, 71, 55])  # counts
F = Y * (1 + 0.12 * np.sin(np.arange(Y.size)))  # a fitted curve; F[0] = Y[0], as for every fit of the toolbox
G = Y * (1 + 0.08 * np.cos(1.7 * np.arange(Y.size)) - 0.08)  # another candidate, also with G[0] = Y[0]
N, NEFF, K1 = Y.size, Y.size - 1, 3  # one GLM sub-epidemic: r, p, K


def penalty(k, nEff):
    return 2 * k + 2 * k * (k + 1) / (nEff - k - 1)


def negbin_logpmf(y, mu, alpha, d, method1):
    variance = {3: mu + alpha * mu, 4: mu + alpha * mu**2, 5: mu + alpha * mu**d}[method1]
    r = mu**2 / (variance - mu)
    return stats.nbinom.logpmf(y, r, r / (r + mu))


def test_the_first_fitted_value_is_the_first_observation_for_every_parameter_vector():
    # The premise of nEff = n - 1: the first point cannot tell two parameter vectors apart.
    t = np.arange(30.0)
    for npatches, onset_fixed, onset_thr in ((1, 0, 0.0), (2, 0, 60.0), (3, 0, 25.0), (3, 1, 0.0)):
        for I0 in (1.0, 7.0, 40.0):
            for scale in (0.6, 1.0, 1.7):
                z = np.concatenate([np.full(npatches, 0.4 * scale), np.full(npatches, 0.9), np.ones(npatches),
                                    np.full(npatches, 500.0 * scale), [1.0, 1.0]])  # fmt: skip
                context = sp.Struct(timevect=t, ydata=np.ones(30), I0=I0, npatches=npatches, onset_fixed=onset_fixed,
                                    onset_thr=onset_thr, flag1=1, method1=0, odeOptions=sp.subepidemicOdeOptions())  # fmt: skip
                _, detail = sp.subepidemicObjective(z, context)
                assert detail.success and detail.curve[0] == pytest.approx(I0, rel=1e-12)


def test_least_squares_aicc_is_the_complete_gaussian_likelihood():
    fval = float(np.sum((Y - F) ** 2))
    adjust, info = sp.subepidemicAICcAdjustment(0, Y, F[0])
    assert adjust == 0 and info.firstPointTerm == 0 and info.logFactorialTerm == 0 and info.nInformative == NEFF
    AICc, part1, part2, k, nEff = sp.getAICc(0, 0, 1, 1, 1, fval, N, 0, adjust)
    assert (k, nEff) == (K1 + 1, NEFF)  # the variance is a parameter; the first point is not counted
    sd = math.sqrt(fval / NEFF)  # maximum-likelihood standard deviation of the 19 informative residuals
    assert part1 == pytest.approx(-2 * stats.norm.logpdf(Y[1:], F[1:], sd).sum(), rel=1e-12)
    assert part2 == pytest.approx(penalty(k, NEFF)) and AICc == pytest.approx(part1 + part2)
    # the same value without the fifth input of the adjustment: nothing to take out
    assert sp.getAICc(0, 0, 1, 1, 1, fval, N, 0)[0] == AICc


@pytest.mark.parametrize("method1", [0, 6])
def test_a_moving_average_does_not_start_at_the_first_observation(method1):
    # Least squares and absolute deviations are fitted to the moving average; the curve still
    # starts at the first observation, so the first residual is a constant that is not zero.
    target = sp.movmean(Y, 7)
    assert target[0] != Y[0]
    residual = target - F
    fval = float(np.sum(residual**2)) if method1 == 0 else float(np.sum(np.abs(residual)))
    adjust, info = sp.subepidemicAICcAdjustment(method1, target, F[0])
    first = (target[0] - Y[0]) ** 2 if method1 == 0 else abs(target[0] - Y[0])
    assert info.firstPointTerm == pytest.approx(first) and adjust == pytest.approx(-first) and first > 0
    part1 = sp.getAICc(method1, method1, 1, 1, 1, fval, N, 0, adjust)[1]
    if method1 == 0:
        sd = math.sqrt(np.sum(residual[1:] ** 2) / NEFF)
        expected = -2 * stats.norm.logpdf(target[1:], F[1:], sd).sum()
    else:
        scale = np.sum(np.abs(residual[1:])) / NEFF  # maximum-likelihood scale of the Laplace distribution
        expected = -2 * stats.laplace.logpdf(target[1:], F[1:], scale).sum()
    assert part1 == pytest.approx(expected, rel=1e-12)


def test_absolute_deviations_aicc_is_the_complete_laplace_likelihood():
    fval = float(np.sum(np.abs(Y - F)))
    adjust, _ = sp.subepidemicAICcAdjustment(6, Y, F[0])
    AICc, part1, part2, k, nEff = sp.getAICc(6, 6, 1, 1, 1, fval, N, 0, adjust)
    assert adjust == 0 and (k, nEff) == (K1 + 1, NEFF)
    assert part1 == pytest.approx(-2 * stats.laplace.logpdf(Y[1:], F[1:], fval / NEFF).sum(), rel=1e-12)
    assert part2 == pytest.approx(penalty(k, NEFF))  # the penalty alone: 2*nEff is part of -2 log L


def test_poisson_aicc_is_the_complete_poisson_likelihood():
    fval = float(-np.sum(Y * np.log(F) - F))  # what the objective returns: no sum(log(y!))
    adjust, info = sp.subepidemicAICcAdjustment(1, Y, F[0])
    assert info.logFactorialTerm == pytest.approx(special.gammaln(Y[1:] + 1).sum())
    assert info.firstPointTerm == pytest.approx(F[0] - Y[0] * math.log(F[0]))
    AICc, part1, part2, k, nEff = sp.getAICc(1, 1, 1, 1, 1, fval, N, 0, adjust)
    assert (k, nEff) == (K1, NEFF)
    assert part1 == pytest.approx(-2 * stats.poisson.logpmf(Y[1:], F[1:]).sum(), rel=1e-12)
    assert part1 > 0 and AICc == pytest.approx(part1 + penalty(K1, NEFF))


@pytest.mark.parametrize("method1, extra", [(3, 1), (4, 1), (5, 2)])
def test_negative_binomial_aicc_is_the_complete_likelihood(method1, extra):
    alpha, d = 0.7, 1.4
    fval = sp.subepidemicNegativeBinomialNLL(Y, F, alpha, d, method1)
    adjust, info = sp.subepidemicAICcAdjustment(method1, Y, F[0], alpha, d)
    assert info.firstPointTerm == pytest.approx(sp.subepidemicNegativeBinomialNLL(Y[:1], F[:1], alpha, d, method1))
    AICc, part1, part2, k, nEff = sp.getAICc(method1, method1, 1, 1, 1, fval, N, 0, adjust)
    assert (k, nEff) == (K1 + extra, NEFF)
    assert part1 == pytest.approx(-2 * negbin_logpmf(Y[1:], F[1:], alpha, d, method1).sum(), rel=1e-11)
    assert AICc == pytest.approx(part1 + penalty(k, NEFF))


def test_the_data_term_does_not_change_the_comparison_of_two_candidates():
    # It is the same for every candidate of a run, so the difference is that of the objectives.
    fvalF = float(-np.sum(Y * np.log(F) - F))
    fvalG = float(-np.sum(Y * np.log(G) - G))
    adjust = sp.subepidemicAICcAdjustment(1, Y, Y[0])[0]
    difference = (
        sp.getAICc(1, 1, 1, 1, 1, fvalF, N, 0, adjust)[0] - sp.getAICc(1, 1, 1, 1, 1, fvalG, N, 0, adjust)[0]
    )
    assert difference == pytest.approx(2 * (fvalF - fvalG), rel=1e-10)
    # the complete Gaussian likelihood differs from the earlier n*log(SSE) by a constant as well,
    # apart from the sample size: nEff*log(SSE_F/SSE_G) instead of n*log(SSE_F/SSE_G)
    sseF, sseG = float(np.sum((Y - F) ** 2)), float(np.sum((Y - G) ** 2))
    difference = sp.getAICc(0, 0, 1, 1, 1, sseF, N, 0)[0] - sp.getAICc(0, 0, 1, 1, 1, sseG, N, 0)[0]
    assert difference == pytest.approx(NEFF * math.log(sseF / sseG), rel=1e-10)


def test_aicc_adjustment_conventions_and_input_checks():
    # a fitted value of 0 is scored as 0.001, as in the objective
    adjust, info = sp.subepidemicAICcAdjustment(1, [0.0, 3, 5], 0.0)
    assert info.firstPointTerm == pytest.approx(0.001) and info.logFactorialTerm == pytest.approx(math.log(6 * 120))
    # the data term uses floor(y), as the optimizer does: log(3!) + log(5!) for 3.9 and 5.2
    assert sp.subepidemicAICcAdjustment(1, [4.0, 3.9, 5.2], 4.0)[1].logFactorialTerm == pytest.approx(math.log(6 * 120))
    # least squares and absolute deviations have no data term
    assert sp.subepidemicAICcAdjustment(0, Y, Y[0])[0] == 0 and sp.subepidemicAICcAdjustment(6, Y, Y[0])[0] == 0
    for bad in (lambda: sp.subepidemicAICcAdjustment(2, Y, Y[0]), lambda: sp.subepidemicAICcAdjustment(0, [], 1.0),
                lambda: sp.subepidemicAICcAdjustment(0, [1.0, np.nan], 1.0), lambda: sp.subepidemicAICcAdjustment(0, Y, np.inf),
                lambda: sp.getAICc(0, 0, 1, 1, 1, 10.0, 20, 0, -11.0)):  # fmt: skip
        with pytest.raises(SubEpiPredictError) as e:
            bad()
        assert identifier_of(e) == "SubEpiPredict:AICcAdjustment"
    # rounding may leave a sum of squares a hair below zero: it is zero, a perfect fit
    assert sp.getAICc(0, 0, 1, 1, 1, 10.0, 20, 0, -10.0 - 1e-12)[0] == -math.inf


def test_aicc_sample_size_and_data_requirement():
    # fixI0 = 1 (every fit of the toolbox): the first point does not count
    assert sp.getAICc(1, 1, 1, 1, 1, 100.0, 30, 0)[4] == 29
    # fixI0 = 0: the initial value is a parameter and every point counts
    AICc, part1, part2, k, nEff = sp.getAICc(1, 1, 1, 1, 0, 100.0, 30, 0)
    assert (k, nEff) == (K1 + 1, 30) and part2 == pytest.approx(penalty(4, 30)) and part1 == 200.0
    # without the adjustment a count likelihood is 2*fval, with the new sample size
    assert sp.getAICc(3, 3, 1, 1, 1, -545989.6316, 75, 0)[:3] == pytest.approx(
        (2 * -545989.6316 + penalty(4, 74), 2 * -545989.6316, penalty(4, 74))
    )


def test_least_squares_data_requirement_is_the_same_for_every_dist1():
    # 3 GLM sub-epidemics with least squares: 11 parameters. The first point does not count, so 14 points
    # are needed (12 informative points are not more than k + 1 = 12).
    for dist1 in (0, 1, 2):
        assert sp.getAICc(0, dist1, 3, 1, 1, 50.0, 13, 0)[0] == math.inf
        assert math.isfinite(sp.getAICc(0, dist1, 3, 1, 1, 50.0, 13 + 1, 0)[0])


def test_aicc_is_infinite_when_the_data_cannot_support_the_model():
    assert sp.get_nparams(0, 0, 3, 1, 1, 0) == 11
    for n in (13 - 2, 13):
        AICc, part1, part2, k, nEff = sp.getAICc(0, 0, 3, 1, 1, 50.0, n, 0)
        assert AICc == math.inf and math.isnan(part1) and part2 == math.inf and (k, nEff) == (11, n - 1)
    assert math.isfinite(sp.getAICc(0, 0, 3, 1, 1, 50.0, 13 + 1, 0)[0])


# ---- error structures -----------------------------------------------------------

CUM = np.cumsum(np.array([5.0, 20, 60, 150, 300, 420, 380, 200]))
MEAN = np.diff(CUM)
M = 40000


def draws(dist1, factor1=None, d=None, seed=11):
    return sp.AddPoissonError(CUM, M, dist1, factor1, d, rng=np.random.default_rng(seed))


def test_first_row_is_not_perturbed_and_shape():
    c = draws(1)
    assert c.shape == (CUM.size, M) and np.all(c[0] == CUM[0])
    assert sp.AddPoissonError(CUM, 0, 1).shape == (CUM.size, 0)
    assert sp.AddPoissonError([7.0], 3, 3, 0.5).tolist() == [[7.0, 7.0, 7.0]]


@pytest.mark.parametrize(
    "dist1, factor1, d, variance",
    [
        (0, 12.0, None, lambda m: np.full(m.shape, 144.0)),
        (1, None, None, lambda m: m),
        (2, 4.0, None, lambda m: 4.0 * m),
        (3, 2.5, None, lambda m: m + 2.5 * m),
        (4, 0.05, None, lambda m: m + 0.05 * m**2),
        (5, 0.3, 1.5, lambda m: m + 0.3 * m**1.5),
        (6, 9.0, None, lambda m: np.full(m.shape, 2 * 81.0)),
    ],
)
def test_mean_and_variance_of_every_error_structure(dist1, factor1, d, variance):
    c = draws(dist1, factor1, d)[1:]
    expected = variance(MEAN)
    se = np.sqrt(expected / M)
    assert np.all(np.abs(c.mean(axis=1) - MEAN) < 6 * se)
    assert np.allclose(c.var(axis=1, ddof=1), expected, rtol=0.08)
    if dist1 in (1, 2, 3, 4, 5):
        assert np.all(c >= 0) and np.all(c == np.round(c))


def test_zero_mean_and_zero_dispersion():
    flat = np.array([3.0, 3.0, 10.0, 10.0])
    for dist1, factor1 in ((1, None), (2, 3.0), (3, 2.0), (4, 0.1), (5, 0.1)):
        c = sp.AddPoissonError(flat, 50, dist1, factor1, 1.3)
        assert np.all(c[1] == 0) and np.all(c[3] == 0) and np.all(np.isfinite(c))
    # zero overdispersion is the Poisson limit
    for dist1, factor1 in ((2, 1.0), (3, 0.0), (4, 0.0), (5, 0.0)):
        c = sp.AddPoissonError(CUM, 20000, dist1, factor1, 1.3, rng=np.random.default_rng(2))[1:]
        assert np.allclose(c.var(axis=1, ddof=1), MEAN, rtol=0.1)


def test_same_seed_same_curves():
    sp.rng(5)
    a = sp.AddPoissonError(CUM, 7, 3, 1.5)
    sp.rng(5)
    assert np.array_equal(sp.AddPoissonError(CUM, 7, 3, 1.5), a)
    assert not np.array_equal(sp.AddPoissonError(CUM, 7, 3, 1.5), a)


def test_warnings_for_underdispersion_and_decreasing_curves():
    with pytest.warns(SubEpiPredictWarning, match="UnderdispersedFactor"):
        c = sp.AddPoissonError(CUM, 5000, 2, 0.4, rng=np.random.default_rng(1))
    assert np.allclose(c[1:].var(axis=1, ddof=1), MEAN, rtol=0.2)  # Poisson instead
    down = np.array([10.0, 30.0, 25.0, 40.0])
    with pytest.warns(SubEpiPredictWarning, match="DecreasingCurve"):
        c = sp.AddPoissonError(down, 100, 1)
    assert np.all(c[2] == 0)
    # ODE noise on a plateau is passed over silently
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sp.AddPoissonError(np.array([10.0, 1000.0, 1000.0 - 1e-7]), 10, 3, 1.0)


@pytest.mark.parametrize(
    "args",
    [([], 1, 1), ([1, np.nan], 1, 1), ([1, 2], -1, 1), ([1, 2], 1.5, 1), ([1, 2], 1, 7), ([1, 2], 1, 3),
     ([1, 2], 1, 3, -0.5), ([1, 2], 1, 0, np.nan), ([1, 2], 1, 5, 0.5, 0), ([1, 2], 1, 3, [1, 2])],
)
def test_error_generator_checks_its_inputs(args):
    with pytest.raises(SubEpiPredictError) as e:
        sp.AddPoissonError(*args)
    assert identifier_of(e) == "SubEpiPredict:ErrorGenerator"


def test_mean_variance_ratio():
    data = np.array([2.0, 4, 6, 8, 10, 12, 14, 16, 18])
    ratios, bins = sp.getMeanVarianceRatio(data, 3, 2)  # moving windows starting at every point
    assert ratios.shape == (6, 3) and bins.tolist() == [1, 2, 3, 4, 5, 6]
    assert ratios[0].tolist() == [1.0, 4.0, 4.0]  # var([2 4 6]) = 4, mean 4
    ratios, bins = sp.getMeanVarianceRatio(data, 3, 1)  # consecutive windows
    assert ratios[:, 1].tolist() == [4.0, 10.0] and bins.tolist() == [2.0, 5.0]
