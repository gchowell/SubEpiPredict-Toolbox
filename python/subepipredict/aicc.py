"""AICc and the number of estimated parameters (``getAICc.m``, ``get_nparams.m``)."""

from __future__ import annotations

import math

import numpy as np
from scipy.special import gammaln

from .errors import SubEpiPredictError
from .utils import Struct


def get_nparams(method1, dist1, npatches, flag1, fixI0, onset_fixed, freeMask=None):
    """Count estimated likelihood parameters, including profiled and grid-searched terms.

    freeMask is UB > LB in [r, p, a, K, alpha, d] layout. Omit it for the
    default kernel bounds. dist1 selects bootstrap noise and does not enter k.
    """
    growth = [True, flag1 in (0, 1, 2), flag1 in (2, 4), flag1 != 0]
    used = np.r_[np.repeat(growth, int(npatches)), method1 in (3, 4, 5), method1 == 5]
    if freeMask is not None:
        mask = np.asarray(freeMask, dtype=bool).ravel()
        if mask.size != used.size:
            raise SubEpiPredictError("SubEpiPredict:ParameterDimensionMismatch", "Expected 4*npatches+2 mask entries.")
        used &= mask
    k = int(np.count_nonzero(used))
    k += int(npatches > 1 and onset_fixed == 0)  # threshold selected on the grid
    k += int(fixI0 == 0)
    k += int(method1 in (0, 6))  # profiled Gaussian variance or Laplace scale
    return k


def getAICc(method1, dist1, npatches, flag1, fixI0, fval, n, onset_fixed, fvalAdjust=None, freeMask=None):
    """Corrected Akaike information criterion of a fitted model.

    Port of ``getAICc.m``. ``fval`` is the objective at the optimum (SSE for
    method 0, sum of absolute deviations for method 6, negative log-likelihood
    without its data-only term for the count likelihoods), ``n`` the
    number of points of the fitted series and ``fvalAdjust`` the amount that
    completes ``fval`` to the likelihood of the points that carry information
    (:func:`subepidemicAICcAdjustment`; omitted or ``None``: 0).

    Pass ``freeMask=UB > LB`` for a fitted candidate with custom bounds.
    Returns ``(AICc, part1, part2, numparams, nEff)``. With
    ``S = fval + fvalAdjust``:

    * ``part1`` is -2 log L of the informative points:
      ``nEff*log(S/nEff) + nEff*log(2*pi) + nEff`` for least squares (complete
      Gaussian likelihood), ``2*nEff*log(2*S/nEff) + 2*nEff`` for absolute
      deviations (Laplace) and ``2*S`` otherwise;
    * ``part2 = 2k + 2k(k+1)/(nEff-k-1)`` with ``k = numparams``;
    * ``nEff = n - 1`` when ``fixI0 = 1`` (the toolbox always fits that way):
      the first observation is the given initial condition.

    Fit revision m3 (December 2026), as in GrowthPredict and QuantDiffForecast. Before:
    ``n*log(SSE)`` for least squares, ``2*fval`` without ``sum(log(y!))`` for
    the count likelihoods, and ``n`` points. Within one run the first two
    changes add the same constant to every candidate; the third changes AICc
    differences slightly, and a candidate needs one more data point.

    The small-sample term is defined only for ``nEff > numparams + 1``;
    otherwise ``AICc = inf`` so that a model with more parameters than the data
    support can never be ranked ahead of a valid one.
    """
    if fvalAdjust is None:
        fvalAdjust = 0.0
    numparams = get_nparams(method1, dist1, npatches, flag1, fixI0, onset_fixed, freeMask)

    nEff = n - 1 if fixI0 == 1 else n

    if nEff - numparams - 1 <= 0:
        return math.inf, math.nan, math.inf, numparams, nEff

    part2 = 2 * numparams + (2 * numparams * (numparams + 1)) / (nEff - numparams - 1)

    S = fval + fvalAdjust
    if method1 in (0, 6) and S < 0:
        # Taking the first point out of a sum of squares or of absolute
        # deviations cannot leave less than zero, except by rounding.
        if S < -1e-9 * max(1.0, abs(fval)):
            raise SubEpiPredictError(
                "SubEpiPredict:AICcAdjustment",
                "fvalAdjust = %g removes more than the objective holds (fval = %g)." % (fvalAdjust, fval),
            )
        S = 0.0

    with_log = lambda v: math.log(v) if v > 0 else (-math.inf if v == 0 else math.nan)  # noqa: E731
    if method1 == 0:
        part1 = nEff * with_log(S / nEff) + nEff * math.log(2 * math.pi) + nEff
    elif method1 == 6:
        part1 = 2 * nEff * with_log(2 * S / nEff) + 2 * nEff
    else:
        part1 = 2 * S
    return part1 + part2, part1, part2, numparams, nEff


def subepidemicAICcAdjustment(method1, ydata, firstFitted, alpha=None, d=None):
    """Complete the fitting objective to the likelihood AICc needs.

    Returns ``(fvalAdjust, info)``. Count likelihoods restore the log-factorial
    constant over observations 2 through n. For methods 0, 1 and 6, subtract
    the first fitted point's objective term. Negative-binomial objectives
    already exclude it, so their ``firstPointTerm`` is zero. The optional
    ``alpha`` and ``d`` arguments are retained for compatibility.
    """
    if not (_is_number(method1) and method1 in (0, 1, 3, 4, 5, 6)):
        raise SubEpiPredictError("SubEpiPredict:AICcAdjustment", "method1 must be 0, 1, 3, 4, 5 or 6.")
    try:
        y = np.asarray(ydata, dtype=float).ravel()
    except (TypeError, ValueError):
        y = np.empty(0)
    if not (y.size > 0 and np.all(np.isfinite(y))):
        raise SubEpiPredictError("SubEpiPredict:AICcAdjustment", "ydata must be a nonempty finite real vector.")
    if not (_is_number(firstFitted) and math.isfinite(float(firstFitted)) and float(firstFitted) >= 0):
        raise SubEpiPredictError("SubEpiPredict:AICcAdjustment", "firstFitted must be finite and nonnegative.")
    y1 = float(y[0])
    f1 = float(firstFitted)

    logFactorialTerm = 0.0
    if method1 in (1, 3, 4, 5):
        logFactorialTerm = float(np.sum(gammaln(np.maximum(np.floor(y[1:]), 0) + 1)))

    with np.errstate(all="ignore"):
        if method1 == 0:
            firstPointTerm = (y1 - f1) ** 2
        elif method1 == 6:
            firstPointTerm = abs(y1 - f1)
        elif method1 == 1:
            if y1 < 0 or (y1 > 0 and f1 == 0):
                raise SubEpiPredictError(
                    "SubEpiPredict:AICcAdjustment", "Invalid first Poisson count or zero mean for a positive count."
                )
            firstPointTerm = f1 if y1 == 0 else float(f1 - y1 * np.log(f1))
        else:
            firstPointTerm = 0.0  # already excluded from the NB objective
    if not math.isfinite(firstPointTerm):
        raise SubEpiPredictError(
            "SubEpiPredict:AICcAdjustment",
            "The term of the first point is not a finite real number (method1 = %d, first value %g, "
            "first fitted value %g)." % (method1, y1, f1),
        )

    fvalAdjust = logFactorialTerm - firstPointTerm
    info = Struct(logFactorialTerm=logFactorialTerm, firstPointTerm=firstPointTerm, nInformative=int(y.size - 1))
    return fvalAdjust, info


def _is_number(v):
    if isinstance(v, (bool, np.bool_)):
        return False
    if isinstance(v, (int, float, np.integer, np.floating)):
        return True
    return isinstance(v, np.ndarray) and v.size == 1 and v.dtype.kind in "iuf"
