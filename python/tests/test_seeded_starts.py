"""Regression tests for one-component starts and seeded bootstrap draws."""

import numpy as np
import pytest

import subepipredict as toolbox
from subepipredict.utils import _stage_rng


@pytest.mark.parametrize("flag", range(6))
def test_one_component_initial_guess(flag):
    y = np.array([4., 6., 9., 15., 30., 50., 41., 22.])
    lo, hi, _, initial = toolbox.subepidemicSearchSpace(1, y, flag, 5)
    expected_r = 1 - y[0] / y.sum() if flag == 5 else 0.1
    assert initial[0] == pytest.approx(expected_r)
    assert initial[1] == (0.9 if flag <= 2 else 1)
    assert initial[2] == 1
    if flag != 0:
        assert initial[3] == y.sum()
    np.testing.assert_array_equal(initial[-2:], [1, 1])
    assert np.all((lo <= initial) & (initial <= hi))


def test_fixed_coordinates_do_not_consume_random_draws():
    # Include both a zero and a nonzero free seed, then insert two fixed
    # coordinates. Neither multiplicative nor additive jitter may shift.
    def generate(z0, low, high):
        box = toolbox.subepidemicUnitMap("make", dict(
            z0=z0, LB=low, UB=high, isLog=np.zeros(len(z0), dtype=bool),
        ))
        rng = np.random.default_rng(1307)
        starts = toolbox.subepidemicStartPoints(box, 3, 2, rng=rng)
        return starts, rng.standard_normal(8)

    compact, after = generate([0., 2.], [-1., 0.], [1., 6.])
    padded, after_padded = generate([1., 0., 0., 2.], [1., -1., 0., 0.], [1., 1., 0., 6.])
    assert compact.shape == (6, 2)
    np.testing.assert_array_equal(padded[:, [1, 3]], compact)
    np.testing.assert_array_equal(padded[:, [0, 2]], np.tile([1., 0.], (6, 1)))
    np.testing.assert_array_equal(after_padded, after)


def test_random_streams_are_distinct_and_independent_of_call_order():
    keys = [(1307, stage, 1, 0) for stage in ("search", "data", "refit", "forecast")]
    keys += [(1307, "data", 1, 1), (1307, "data", 2, 0), (1308, "data", 1, 0)]
    draws = {key: _stage_rng(*key).random(8) for key in keys}
    assert len({tuple(x) for x in draws.values()}) == len(keys)
    for key in reversed(keys):
        np.testing.assert_array_equal(_stage_rng(*key).random(8), draws[key])


def test_changing_refit_starts_preserves_each_bootstrap_sample(tmp_path, input_dir):
    # One free growth parameter keeps this public-runner check inexpensive.
    opts = toolbox.options_SARSsingapore2003().replace(
        caddate1="04-21-2003", calibrationperiod1=16, npatches_fixed=1, topmodelsx=1,
        flag1=1, method1=1, dist1=1, numstartpoints=1, B=3,
    )
    settings = dict(rngSeed=1307, fitMaxAttempts=1, pLB=0, pUB=0,
                    rLB=0.01, rUB=30, KLB=10000, KUB=10000)
    fits = []
    for n in (0, 3):
        result = toolbox.Run_Fit_subepidemicFramework(
            opts.outbreakx, opts.caddate1, options=opts, input_dir=input_dir,
            output_dir=str(tmp_path / str(n)), plot=False, verbose=False,
            fit_settings=dict(settings, bootstrapStarts=n),
        )[0]
        fit = result.ranked[0]
        assert np.all(fit.bootstrapDiagnostics.success)
        assert not np.any(fit.bootstrapDiagnostics.usedFallback)
        fits.append(fit)

    a, b = fits
    np.testing.assert_array_equal(a.bestfit, b.bestfit)
    np.testing.assert_array_equal(a.curves, b.curves)
    # Reconstruct each raw Poisson draw separately, including those after
    # the first refit would have consumed a different number of random draws.
    for j in range(opts.B):
        draw = toolbox.AddPoissonError(
            np.cumsum(a.bestfit), 1, 1, a.factor1, a.d, _stage_rng(1307, "data", 1, j),
        )
        np.testing.assert_array_equal(a.curves[:, j], draw[:, 0])
