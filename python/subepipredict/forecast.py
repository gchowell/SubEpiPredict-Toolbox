"""Forecasts of the ranked models and of their ensembles, with scores.

Ports of ``plotForecast_subepidemicFramework.m``,
``getensemblesubepidemicmodels.m``, ``subepidemicAvailableTopModels.m`` and
``subepidemicSkippedRefits.m``.
"""

from __future__ import annotations

import os

import numpy as np

from .weight_rules import ensemble_weight_rule, write_ensemble_weights

from ._exports import RunExport
from ._fit_records import verified_fit, verified_screen
from .doubling import getDoublingTimeCurve
from .errors import SubEpiPredictError, subepidemicWarning, subepidemicWarningLog
from .figures import (
    COMPONENT_COLORS,
    GRAY7,
    GetAdjustedFontSize,
    date_ticks,
    plot_curves,
    subepidemicPanelGrid,
)
from .io import (
    QUANT_NAMES_RANKED, OutputNames, forecast_dates, getData, load_mat, save_mat, scalar, snapshot_rows, vector,
    writetable,
)
from .model import subepidemicSimulateRefit
from .noise import AddPoissonError
from .optionsets import options as default_options
from .optionsets import options_forecast as default_options_forecast
from .optionsets import resolve_options
from .scores import (
    _clip0,
    computeforecastperformance,
    computeQuantiles,
    computeWIS,
    wis_from_quantiles,
    subepidemicBaselineForecast,
    subepidemicEnsembleWeights,
    subepidemicWeightedQuantile,
)
from .settings import resolve_fit_settings, subepidemicSeed
from .search import unique_rows_stable as unique_rows
from .utils import (
    _stage_rng, cadtemporal_of, data_file_name, datenum, datestr, datevec,
    is_example_dir, num2ordinal, num2str, quantile, select_input_dir,
)

DOUBLING_NAMES = ["i_th doubling", "db mean", "db 95%CI LB", "db 95% CI UB", "prob. i_th doubling"]
MEDIAN_COLUMNS = ["predictive_median", "model_median", "point_forecast", "point_score_uses_model_median", "predictive_mean"]
FORECAST_VALUE_NAMES = ["data", "median", "LB", "UB"] + MEDIAN_COLUMNS


# <============================================================================>
# <================================ Small helpers =============================>
# <============================================================================>


def subepidemicAvailableTopModels(topmodels, names, *, input_dir=None):
    """Return the requested ranks retained by a complete, current fit.

    Check all committed members even if only a subset will be displayed.
    A stray higher rank from an earlier run is never eligible.
    """
    return _retained_ranks(topmodels, verified_fit(names, None, input_dir))


def _retained_ranks(topmodels, committed):
    topmodels = list(topmodels)
    if not topmodels or any(k < 1 or k != int(k) for k in topmodels):
        raise SubEpiPredictError("SubEpiPredict:InvalidSettings", "Ranks must be positive integers.")
    retained = [int(k) for k in topmodels if k <= committed.count]
    if not retained:
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "The fit has none of the requested ranks.")
    if len(retained) < len(topmodels):
        subepidemicWarning(
            "SubEpiPredict:TopModelsCapped",
            "The highest requested rank is %d, but the completed fit has %d.",
            max(topmodels), committed.count,
        )
    return retained


def subepidemicSkippedRefits(label, rank1, nSkipped, nRefits, firstMessage, settings=None):
    """One policy for refits that could not be simulated.

    Port of ``subepidemicSkippedRefits.m``. ``nSkipped`` of the ``nRefits``
    could not be simulated over the forecast period and were left out. None
    skipped: nothing happens. All skipped: error
    ``SubEpiPredict:NoForecastCurves``. Share above the setting
    ``maxSkippedRefitFraction`` (default 0.05): error
    ``SubEpiPredict:TooManyRefitsSkipped``. Otherwise: warning
    ``SubEpiPredict:ForecastCurvesSkipped``.
    """
    if nSkipped <= 0:
        return
    settings = resolve_fit_settings(settings)
    limit = settings.maxSkippedRefitFraction
    nUsed = nRefits - nSkipped
    if nUsed <= 0:
        raise SubEpiPredictError(
            "SubEpiPredict:NoForecastCurves",
            "%s, ranked model %d: none of the %d refits could be simulated over the forecast period. "
            "First failure: %s" % (label, rank1, nRefits, firstMessage),
        )
    if nSkipped / nRefits > limit:
        raise SubEpiPredictError(
            "SubEpiPredict:TooManyRefitsSkipped",
            "%s, ranked model %d: %d of %d refits could not be simulated over the forecast period. "
            "That is more than the share allowed (maxSkippedRefitFraction = %g). First failure: %s"
            % (label, rank1, nSkipped, nRefits, limit, firstMessage),
        )
    subepidemicWarning(
        "SubEpiPredict:ForecastCurvesSkipped",
        "%s, ranked model %d: %d of %d refits could not be simulated over the forecast period and were left out. "
        "The result rests on %d refits. First failure: %s",
        label, rank1, nSkipped, nRefits, nUsed, firstMessage,
    )  # fmt: skip


def load_ranked(names, rank, *, committed=None, input_dir=None):
    """The saved fit of one ranked model as a Struct of plain values.

    Reads ``modifiedLogisticPatch-ensem-...-rank-<k>.mat`` and unwraps the
    variables the fit-plot, forecast and Rt functions use.
    """
    if committed is None:
        committed = verified_fit(names, None, input_dir)
    if not 1 <= rank <= committed.count or rank != int(rank):
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Rank outside the completed fit.")
    raw = load_mat(names.ranked_mat(rank))
    if raw.get("fitRunId") != committed.runId or "rank1" not in raw or scalar(raw.rank1) != rank:
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Rank changed during reporting.")
    npatches = int(scalar(raw.npatches))
    nz = 4 * npatches + 2
    S = raw.copy()
    S.npatches = npatches
    S.onset_thr = scalar(raw.onset_thr)
    S.AICc_best = scalar(raw.AICc_best)
    S.data1 = np.asarray(raw.data1, dtype=float).reshape(-1, 2)
    S.data = np.asarray(raw.data, dtype=float).reshape(-1, 2) if "data" in raw else S.data1
    S.Phatss = np.asarray(raw.Phatss, dtype=float).reshape(-1, nz)
    S.curves = np.asarray(raw.curves, dtype=float)
    if S.curves.shape[0] != S.data1.shape[0]:
        S.curves = S.curves.reshape(S.data1.shape[0], -1)
    S.bestfit = vector(raw.bestfit) if "bestfit" in raw else None
    S.P0 = vector(raw.P0) if "P0" in raw else None
    S.relativelik_i = vector(raw.relativelik_i)
    S.t_window = vector(raw.t_window).astype(int)
    S.timelags = int(scalar(raw.timelags))
    S.flag1 = int(vector(raw.flag1)[0])
    S.M = S.Phatss.shape[0]
    f = np.asarray(raw.get("factor1", np.zeros(0)), dtype=float).ravel()
    S.factor1 = float(f[0]) if f.size else None
    S.rank1 = int(scalar(raw.rank1)) if "rank1" in raw else int(rank)
    S.outbreak1 = int(scalar(raw.outbreak1)) if "outbreak1" in raw else int(names.outbreakx)
    return S


def _doubling_summary(curves1, DT, M, weights=None):
    """Sequence of doubling times over the curves (columns) and their mean.

    Returns ``(seq_doublingtimes, param_doubling)``: rows ``[i, mean, 95% LB,
    95% UB, share of curves with an i-th doubling]`` and ``[mean, LB, UB]`` of
    the mean doubling time of a curve. With ``weights`` every curve enters
    with its weight (ensembles); the share is then a share of the weight.
    """
    n = curves1.shape[1]
    meandoublingtime = np.full(n, np.nan)
    doublingtimess = np.full((30, n), np.nan)
    maxd = 1
    for j in range(n):
        _, _, _, doublingtimes = getDoublingTimeCurve(np.maximum(curves1[:, j], 0), DT, 0)
        doublingtimess[: doublingtimes.size, j] = doublingtimes
        maxd = max(maxd, doublingtimes.size)
        if doublingtimes.size:
            meandoublingtime[j] = np.mean(doublingtimes)
    doublingtimess = doublingtimess[:maxd, :]

    seq = []
    for j in range(maxd):
        index1 = np.flatnonzero(~np.isnan(doublingtimess[j, :]))
        if weights is None:
            if index1.size == 0:
                seq.append([j + 1, np.nan, np.nan, np.nan, 0.0])
            else:
                v = doublingtimess[j, index1]
                seq.append([j + 1, np.mean(v), quantile(v, 0.025), quantile(v, 0.975), index1.size / M])
        else:
            if index1.size == 0:
                seq.append([j + 1, np.nan, np.nan, np.nan, 0.0])
            else:
                wj = weights[index1]
                v = doublingtimess[j, index1]
                lim = subepidemicWeightedQuantile(v, [0.025, 0.975], wj)[0]
                seq.append([j + 1, np.sum(wj * v) / np.sum(wj), lim[0], lim[1], np.sum(wj) / np.sum(weights)])
    seq = np.array(seq, dtype=float).reshape(-1, 5)

    index1 = np.flatnonzero(~np.isnan(meandoublingtime))
    if index1.size == 0:  # no curve doubled
        param_doubling = np.array([np.nan, np.nan, np.nan])
    elif weights is None:
        v = meandoublingtime[index1]
        param_doubling = np.array([np.mean(v), quantile(v, 0.025), quantile(v, 0.975)])
    else:
        wj = weights[index1]
        v = meandoublingtime[index1]
        lim = subepidemicWeightedQuantile(v, [0.025, 0.975], wj)[0]
        param_doubling = np.array([np.sum(wj * v) / np.sum(wj), lim[0], lim[1]])
    return seq, param_doubling


def _forecast_observations(cumulative1, cadtemporal, caddisease, datatype, cadregion, DT,
                           datevecfirst1, datevecend1, dates, nfit, area, input_dir):
    publication = datevecend1 if DT == 365 else datenum(datevecend1)
    if snapshot_rows(datevecfirst1, publication, DT) <= snapshot_rows(datevecfirst1, dates[nfit - 1], DT):
        return np.empty(0)
    # getData takes the preceding year for annual data and the first target for daily/weekly data.
    lookup_date = datevec(dates[nfit - 1 if DT == 365 else nfit])
    try:
        return getData(cumulative1, cadtemporal, caddisease, datatype, cadregion, DT,
                       datevecfirst1, datevecend1, lookup_date, area, len(dates) - nfit,
                       input_dir, allow_no_followup=True)
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f"{exc} Supply the verification snapshot in the same folder as the calibration data "
            "or set getperformance=0 to issue an unscored forecast."
        ) from exc


def _write_forecast_table(path, DT, dates, observed, median, lower, upper, model_median, predictive_mean):
    date_columns = np.array([datevec(day) for day in dates])
    date_names = ["year", "month", "day"]
    if DT == 365:
        date_columns = date_columns[:, :1]
        date_names = ["year"]
    point = _clip0(median)
    values = np.column_stack([date_columns, observed, median, lower, upper, point,
                              model_median, point, np.zeros(len(median)), predictive_mean])
    writetable(path, values, date_names + FORECAST_VALUE_NAMES)


def _write_forecast_quantiles(path, DT, dates, calibration, forecast):
    values = np.vstack([calibration, forecast])
    columns = QUANT_NAMES_RANKED
    if DT == 365:
        values = np.column_stack([values, [datevec(day)[0] for day in dates]])
        columns = columns + ["year"]
    writetable(path, values, columns)


def _predictive_mean(draws, weights=None):
    """Mean of nonnegative predictive draws, renormalizing over available draws."""
    x = np.maximum(np.asarray(draws, dtype=float), 0)
    if weights is None:
        return np.nanmean(x, axis=1)
    available = ~np.isnan(x)
    totals = available @ weights
    return np.divide(np.where(available, x, 0) @ weights, totals,
                     out=np.full(x.shape[0], np.nan), where=totals > 0)


def _interval_panel(ax, timevect2, LB1, UB1, median, data1, timevect_end, fs, targets=()):
    """Gray 95% band, median, limits, data and the line at the end of the calibration period."""
    ax.fill_between(timevect2, LB1, UB1, color=(0.8, 0.8, 0.8))
    ax.plot(timevect2, median, "r-", linewidth=2)
    ax.plot(timevect2, LB1, "k--", linewidth=2)
    ax.plot(timevect2, UB1, "k--", linewidth=2)
    ax.plot(data1[:, 0], data1[:, 1], "ko", markerfacecolor="none", markeredgewidth=1.5)
    # A miss can lie outside the band, even after a gap in the target series.
    values = np.concatenate((LB1, UB1, median, data1[:, 1], targets))
    finite = values[np.isfinite(values)]
    bottom = 1.2 * float(np.min(finite, initial=0))
    peak = float(np.max(finite, initial=0))
    top = 1.2 * peak if peak > 0 else 1.0
    ax.set_xlim(0, len(timevect2) - 1)
    ax.set_ylim(bottom, top)
    ax.plot([timevect_end, timevect_end], [bottom, top], "k--", linewidth=2)
    ax.tick_params(labelsize=fs - 3)


# <============================================================================>
# <================================= Ensembles ================================>
# <============================================================================>


def _scores_at_lead(issued, actual, point):
    """WIS, point forecast absolute error and 95% interval coverage per target."""
    lower, upper = issued[:, 1], issued[:, 21]
    valid = np.isfinite(actual) & np.isfinite(lower) & np.isfinite(upper)
    coverage = np.where(valid, 100.0 * ((actual >= lower) & (actual <= upper)), np.nan)
    return np.column_stack((wis_from_quantiles(issued, actual), abs(actual-point), coverage))


def getensemblesubepidemicmodels(
    cumulative1, cadfilename1, datevecfirst1, npatches_fixed, onset_fixed, smoothfactor1, outbreakx, cadregion,
    caddate1, caddisease, datatype, flag1, method1, dist1, calibrationperiod1, topmodels1, forecastingperiod,
    getperformance, weight_type1, WISC_hash, WISF_hash, printscreen1, ensemblePanelGrid=None, *,
    input_dir=None, output_dir="./output", return_point_median=False, verified_observations=None,
    _expected_run_id=None, _export_dir=None,
):  # fmt: skip
    """Ensemble forecast of the top-ranked models ``topmodels1`` and its scores.

    Port of ``getensemblesubepidemicmodels.m``. The ensemble is the mixture of
    its members: member k with weight ``w(k)``
    (:func:`subepidemicEnsembleWeights`) gives ALL its curves, each with
    weight ``w(k)/M``; medians, intervals, quantiles and scores of the
    ensemble are weighted quantiles (:func:`subepidemicWeightedQuantile`).

    The function reads the ranking (``ABC-ensem-...mat``) and the forecast
    curves of the members (``Forecast-modifiedLogisticPatch-...-rank-<k>.mat``,
    written by :func:`plotForecast_subepidemicFramework`) from ``output_dir``
    and writes ``quantileTimes-Ensemble(k)-``, ``doublingTimes-Ensemble(k)-``
    and ``Ensemble(k)-...csv``.

    The arguments are those of the MATLAB function; ``topmodels1`` holds the
    ONE-BASED ranks of the members (1 to k), ``WISC_hash`` supplies calibration scores for codes 2 and 3.

    Returns ``(RMSECS, MSECS, MAECS, PICS, MISCS, WISC, RMSEFS, MSEFS, MAEFS,
    PIFS, MISFS, WISFS, forecast1, quantilesc, quantilesf)``; ``forecast1``
    has the columns median, upper and lower 95% limit.
    """
    ranks = np.asarray(topmodels1).ravel()
    if not len(ranks) or np.any(ranks < 1) or np.any(ranks != np.floor(ranks)):
        raise SubEpiPredictError("SubEpiPredict:InvalidSettings", "Ranks must be positive integers.")
    topmodels1 = [int(k) for k in ranks]
    last = topmodels1[-1]

    abcName = (
        "ABC-ensem-npatchesfixed-%s-onsetfixed-%s-smoothing-%s-%s-flag1-%s-method-%s-dist-%s-calibrationperiod-%s.mat"
        % (num2str(npatches_fixed), num2str(onset_fixed), num2str(smoothfactor1), cadfilename1, num2str(flag1),
           num2str(method1), num2str(dist1), num2str(calibrationperiod1))
    )  # fmt: skip
    abc = load_mat(os.path.join(output_dir, abcName))
    if not abc.get("fitRunId") or (_expected_run_id is not None and abc.fitRunId != _expected_run_id):
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Missing or mismatched ranking ID. Refit first.")
    input_dir = select_input_dir(input_dir)
    if _expected_run_id is None:
        # The public helper may also be called outside the verified forecast driver.
        committed = verified_screen(os.path.join(output_dir, abcName), input_dir, abc.fitRunId)
        if max(topmodels1) > committed.count:
            raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Ensemble rank outside the completed fit.")
    RMSES = np.asarray(abc.RMSES, dtype=float).reshape(-1, 3)
    data1 = np.asarray(abc.data1, dtype=float).reshape(-1, 2)
    timevect = data1[:, 0]
    DT = int(scalar(abc.DT))
    cadtemporal = cadtemporal_of(DT)

    # remove any repeated rows: [npatches onset_thr AICc]
    RMSES, _ = unique_rows(RMSES)
    index = np.array(topmodels1) - 1

    weight_type1, _ = ensemble_weight_rule(weight_type1)
    calibration_wis = np.full(len(index), np.nan)
    if WISC_hash is not None and np.size(WISC_hash):
        calibration_wis = np.asarray(WISC_hash, dtype=float).ravel()[index]
    aicc = RMSES[index, 2]
    weights1 = subepidemicEnsembleWeights(weight_type1, aicc, calibration_wis)

    ens1, ens2, w1, w2 = [], [], [], []
    timevect2 = None
    timelags = 0
    draws_dir = output_dir if _export_dir is None else _export_dir
    export_id = None if _export_dir is None else os.path.basename(_export_dir)
    for position, rank1 in enumerate(topmodels1):
        forecastName = (
            "Forecast-modifiedLogisticPatch-ensem-npatchesfixed-%s-onsetfixed-%s-smoothing-%s-%s-flag1-%s-method-%s"
            "-dist-%s-calibrationperiod-%s-forecastingperiod-%s-rank-%s.mat"
            % (num2str(npatches_fixed), num2str(onset_fixed), num2str(smoothfactor1), cadfilename1, num2str(flag1),
               num2str(method1), num2str(dist1), num2str(calibrationperiod1), num2str(forecastingperiod),
               num2str(rank1))
        )  # fmt: skip
        F = load_mat(os.path.join(draws_dir, forecastName))
        if export_id is None:
            export_id = F.get("forecastExportId")
        if not export_id or F.get("forecastExportId") != export_id:
            raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Forecast draws came from different exports.")
        if F.get("fitRunId") != abc.fitRunId or scalar(F.rank1) != rank1:
            raise SubEpiPredictError("SubEpiPredict:IncompleteFit", "Ensemble files came from different fits.")
        curvesforecasts1 = np.asarray(F.curvesforecasts1, dtype=float)
        curvesforecasts2 = np.asarray(F.curvesforecasts2, dtype=float)
        timevect2 = vector(F.timevect2)
        timelags = int(scalar(F.timelags))
        datevecend1 = [int(v) for v in vector(F.datevecend1)]
        M1 = curvesforecasts1.shape[1]
        M2 = curvesforecasts2.shape[1]
        if weights1[position] > 0 and (M1 == 0 or M2 == 0):
            raise SubEpiPredictError("SubEpiPredict:EnsembleEmpty", "A positive-weight member has no forecast curves.")
        if weights1[position] > 0:
            ens1.append(curvesforecasts1)
            w1.append(np.full(M1, weights1[position] / M1))
            ens2.append(curvesforecasts2)
            w2.append(np.full(M2, weights1[position] / M2))

    nfit = len(data1)
    dates = forecast_dates(datevecfirst1, timelags, DT, nfit, forecastingperiod, caddate1)
    if getperformance and forecastingperiod:
        data2 = verified_observations
        if data2 is None:
            data2 = _forecast_observations(cumulative1, cadtemporal, caddisease, datatype, cadregion, DT,
                                           datevecfirst1, datevecend1, dates, nfit, outbreakx, input_dir)
        getperformance = bool(data2.size)
    if not ens1 or not ens2:
        raise SubEpiPredictError(
            "SubEpiPredict:EnsembleEmpty",
            "Ensemble of %d models: no member with a positive weight has forecast curves." % len(topmodels1),
        )
    curvesforecasts1 = np.hstack(ens1)
    curvesforecasts2 = np.hstack(ens2)
    # the weights sum to 1 (they already do unless a member was left out above)
    ensWeights1 = np.concatenate(w1)
    ensWeights1 = ensWeights1 / ensWeights1.sum()
    ensWeights2 = np.concatenate(w2)
    ensWeights2 = ensWeights2 / ensWeights2.sum()

    # Median and 95% limits of the ensemble.
    ensLimits = subepidemicWeightedQuantile(curvesforecasts2, [0.025, 0.5, 0.975], ensWeights2)
    ensMedian = ensLimits[:, 1]
    ensemble_point = _clip0(ensMedian)
    predictive_mean = _predictive_mean(curvesforecasts2, ensWeights2)
    model_median = subepidemicWeightedQuantile(curvesforecasts1, [0.5], ensWeights1)[:, 0]
    LB1 = _clip0(ensLimits[:, 0])
    UB1 = _clip0(ensLimits[:, 2])

    # store forecast curves
    forecast1 = np.column_stack([ensemble_point, UB1, LB1])

    quantilesc, quantilesf, _ = computeQuantiles(data1, curvesforecasts2, forecastingperiod, ensWeights2)

    if _export_dir is None:
        standalone = RunExport(output_dir, "ensemble", abc.fitRunId)
        _export_dir = standalone.folder
    else:
        standalone = None
    names = _EnsembleNames(_export_dir, onset_fixed, flag1, method1, dist1, cadtemporal, caddisease, datatype,
                           cadregion, outbreakx, caddate1)  # fmt: skip

    # Exporting the quantile forecasts
    write_ensemble_weights(
        names.csv("ensemble-weights(%s)" % num2str(last), forecastingperiod, weight_type1, "weighttype"),
        topmodels1, weight_type1, weights1, aicc, calibration_wis,
    )
    _write_forecast_quantiles(
        names.csv("quantileTimes-Ensemble(%s)" % num2str(last), forecastingperiod, weight_type1, "weighttype"),
        DT, dates, quantilesc, quantilesf,
    )  # fmt: skip

    ax = None
    if printscreen1:
        import matplotlib.pyplot as plt

        fs = GetAdjustedFontSize()
        # One panel per ensemble, Ensemble(2) in panel 1.
        if ensemblePanelGrid is None:
            ensemblePanelGrid = [1, max(3, last - 1)]
        if ensemblePanelGrid[0] * ensemblePanelGrid[1] < last - 1:
            ensemblePanelGrid = [int(np.ceil((last - 1) / 3)), 3]
        if plt.fignum_exists(500):
            fig = plt.figure(500)
        else:
            fig = plt.figure(500, figsize=(6.2 * ensemblePanelGrid[1], 4.6 * ensemblePanelGrid[0]))
        ax = fig.add_subplot(ensemblePanelGrid[0], ensemblePanelGrid[1], last - 1)
        _interval_panel(ax, timevect2, LB1, UB1, ensemble_point, data1, timevect[-1], fs,
                        targets=data2 if getperformance and forecastingperiod else ())
        date_ticks(ax, datevecfirst1, timelags, DT, len(timevect2))
        ax.set_ylabel("%s %s" % (caddisease, datatype), fontsize=fs)
        ax.set_title("Ensemble(%s)" % num2str(last), fontsize=fs, fontweight="bold")
        fig.set_facecolor("white")

    # compute doubling times: every curve of every member enters with its weight
    seq_doublingtimes, _ = _doubling_summary(curvesforecasts1, DT, curvesforecasts1.shape[1], ensWeights1)

    # <=============================================================================================>
    # <============================== Save file with doubling time estimates =======================>
    # <=============================================================================================>
    writetable(
        names.csv("doublingTimes-Ensemble(%s)" % num2str(last), forecastingperiod, weight_type1, "weighttype"),
        seq_doublingtimes, DOUBLING_NAMES,
    )  # fmt: skip

    forecastFile = names.csv("Ensemble(%s)" % num2str(last), forecastingperiod, weight_type1, "weighttype")
    empty = np.zeros((0, 2))
    if getperformance:
        horizonScored = int(forecastingperiod * getperformance)
        if horizonScored > 0:
            times2 = data1[-1, 0] + 1 + np.arange(horizonScored)
            if ax is not None:
                ax.plot(times2, data2, "ro", markerfacecolor="none", markeredgewidth=1.5)
            datalatest2 = np.vstack([data1, np.column_stack([times2, data2])])
            observed = np.concatenate([data1[:, 1], data2])
        else:
            datalatest2 = data1
            observed = data1[:, 1]
        # <=============================================================================================>
        # <============================== Save file with forecast ======================================>
        # <=============================================================================================>

        # compute performance metrics
        (RMSECS, MSECS, MAECS, PICS, MISCS, RMSEFS, MSEFS, MAEFS, PIFS, MISFS) = computeforecastperformance(
            data1, datalatest2, ensemble_point, curvesforecasts2, horizonScored, None, ensWeights2
        )
        WISC, WISFS, _, _ = computeWIS(data1, datalatest2, curvesforecasts2, horizonScored, ensWeights2)
    else:
        # No later observations: the forecast is not scored, but the calibration
        # scores need only the calibration data. (They were NaN before, so the
        # file performance-calibration-Ensemble-... of a forecast issued without
        # scores was empty.)
        RMSECS, MSECS, MAECS, PICS, MISCS = computeforecastperformance(
            data1, data1, ensemble_point, curvesforecasts2, 0, None, ensWeights2
        )[:5]
        WISC = computeWIS(data1, data1, curvesforecasts2, 0, ensWeights2)[0]
        RMSEFS = MSEFS = MAEFS = PIFS = MISFS = WISFS = empty
        observed = np.concatenate([data1[:, 1], np.full(int(forecastingperiod), np.nan)])

    _write_forecast_table(forecastFile, DT, dates, observed, ensMedian, LB1, UB1, model_median, predictive_mean)
    result = (RMSECS, MSECS, MAECS, PICS, MISCS, WISC, RMSEFS, MSEFS, MAEFS, PIFS, MISFS, WISFS, forecast1,
            quantilesc, quantilesf)  # fmt: skip
    if standalone is not None:
        standalone.publish(area=outbreakx, origin=caddate1, horizon=forecastingperiod,
                           calibrationperiod1=calibrationperiod1, weight_type1=weight_type1,
                           ranks=topmodels1, scored=bool(getperformance and forecastingperiod))
    if return_point_median:
        if not getperformance or forecastingperiod == 0:
            return result + (np.empty(0),)
        forecast_rows = slice(data1.shape[0], data1.shape[0] + forecastingperiod)
        return result + (ensemble_point[forecast_rows],)
    return result


class _EnsembleNames:
    """CSV names of :func:`getensemblesubepidemicmodels` from its own arguments."""

    def __init__(self, output_dir, onset_fixed, flag1, method1, dist1, cadtemporal, caddisease, datatype, cadregion,
                 outbreakx, caddate1):  # fmt: skip
        self.output_dir = output_dir
        self.onset_fixed = onset_fixed
        self.flag1 = flag1
        self.method1 = method1
        self.dist1 = dist1
        self.cadtemporal = cadtemporal
        self.caddisease = caddisease
        self.datatype = datatype
        self.cadregion = cadregion
        self.outbreakx = outbreakx
        self.caddate1 = caddate1

    csv = OutputNames.csv
    _path = OutputNames._path


# <============================================================================>
# <============================ The forecast function =========================>
# <============================================================================>


def plotForecast_subepidemicFramework(
    outbreakx_pass=None,
    caddate1_pass=None,
    forecastingperiod_pass=None,
    weight_type1_pass=None,
    options=None,
    options_forecast=None,
    fit_settings=None,
    input_dir=None,
    output_dir="./output",
    plot=True,
    verbose=True,
    *,
    include_lead_scores=False,
    _expected_run_id=None, _archive_paths=None,
):
    """Forecast with the ranked models and their ensembles, and score the forecasts.

    Port of ``plotForecast_subepidemicFramework.m``. Run
    :func:`Run_Fit_subepidemicFramework` with the same options first.

    Parameters
    ----------
    outbreakx_pass, caddate1_pass : area and date stamp (None = the options)
    forecastingperiod_pass : forecast horizon (None = ``options_forecast``)
    weight_type1_pass : ensemble weights: -1 equal, 1 Akaike, 2 inverse
        calibration WIS, 3 softmax calibration WIS, 0 as 1. Canonical names are also accepted.
    options, options_forecast : option objects or functions returning them
    fit_settings : fit settings (random seed, skipped-refit limit, baseline window)
    input_dir, output_dir : folders of the data and of the results
    plot : draw the figures (10 ranked forecasts with components, 11 ranked
        forecasts with intervals, 500 ensembles, 400 and 401 scores)

    include_lead_scores : append WIS and 95% coverage (%) at the individual
        lead to the fourth return value. The default keeps its seven columns.

    Every bootstrap parameter vector of a ranked model gives one model
    trajectory over the calibration and forecast period and 20 simulated
    observation series around it. Ensemble(k) combines ranked models 1 to k.
    With ``getperformance = 1`` the forecasts are scored against the later
    observations of the data file dated ``datevecend1``, next to a flat
    baseline (:func:`subepidemicBaselineForecast`).

    Returns
    -------
    ``(performanceTop, performanceEns, performanceBaseline, scoresByHorizonOut)``
        ``performanceTop``: one row per ranked model, ``[rank, MAE, MSE,
        coverage of the 95% PI, WIS, AICc, relative likelihood]``.
        ``performanceEns``: one row per ensemble, ``[size, MAE, MSE, coverage,
        WIS]``. ``performanceBaseline``: ``[MAE, MSE, coverage, WIS]`` of the
        baseline over the full horizon. ``scoresByHorizonOut``: one row per
        model and horizon, ``[model, horizon, MAE, MSE, coverage, WIS, WIS
        relative to the baseline]``; model 0 is the baseline, k ranked model
        k, 100+k Ensemble(k); the scores of horizon h average the first h
        time units. All are empty arrays when ``getperformance = 0``.

    Files (names as in MATLAB): ``quantile-ranked(k)-``,
    ``doublingTimes-ranked(k)-``, ``ranked(k)-``, ``quantileTimes-Ensemble(k)-``,
    ``doublingTimes-Ensemble(k)-``, ``Ensemble(k)-``,
    ``performance-forecasting-topRanked-``, ``performance-forecasting-Ensemble-``,
    ``performance-forecasting-byHorizon-``, ``performance-calibration-topRanked-``
    and ``performance-calibration-Ensemble-...csv``.
    """
    opts = resolve_options(options, default_options)
    fopts = resolve_options(options_forecast, default_options_forecast)
    fitSettings = resolve_fit_settings(fit_settings)

    performanceTop = np.zeros((0, 7))
    performanceEns = np.zeros((0, 5))
    performanceBaseline = np.zeros(0)
    scoresByHorizonOut = np.zeros((0, 9 if include_lead_scores else 7))

    outbreakx = opts.outbreakx if outbreakx_pass is None or np.size(outbreakx_pass) == 0 else outbreakx_pass
    outbreakx = int(np.asarray(outbreakx).ravel()[0])
    caddate1 = opts.caddate1 if caddate1_pass is None or caddate1_pass == "" else caddate1_pass

    cumulative1 = opts.cumulative1
    cadregion = opts.cadregion
    caddisease = opts.caddisease
    datatype = opts.datatype
    datevecfirst1 = opts.datevecfirst1
    datevecend1 = opts.datevecend1
    DT = opts.DT
    cadtemporal = cadtemporal_of(DT)
    npatches_fixed = opts.npatches_fixed
    onset_fixed = opts.onset_fixed
    method1 = opts.method1
    dist1 = opts.dist1
    smoothfactor1 = opts.smoothfactor1
    calibrationperiod1 = opts.calibrationperiod1

    topmodels1 = list(range(1, opts.topmodelsx + 1))
    if npatches_fixed == 1:
        topmodels1 = [1]

    names = OutputNames(opts, outbreakx, caddate1, output_dir)
    cadfilename2 = names.cadfilename2

    # A fresh list of warnings for this run.
    subepidemicWarningLog("start")

    # Verify all saved ranks before writing even the first forecast. A
    # previous run may have left extra ranks above this fit's actual count.
    # Lock calibration and verification to the same directory for the whole forecast.
    input_dir = select_input_dir(input_dir)
    committed = verified_fit(names, opts, input_dir, expected_run=_expected_run_id)
    topmodels1 = _retained_ranks(topmodels1, committed)

    # Random seed (setting rngSeed): the forecast noise repeats from run to run.
    subepidemicSeed("plotForecast_subepidemicFramework", fitSettings, verbose=verbose)

    rows, cols = subepidemicPanelGrid(len(topmodels1))
    # Grid of the ensemble figure: one panel per ensemble, three per row.
    ensemblePanelGrid = [max(1, int(np.ceil((len(topmodels1) - 1) / 3))), 3]

    getperformance = int(fopts.getperformance)
    deletetempfiles = int(fopts.deletetempfiles)
    forecastingperiod = fopts.forecastingperiod if forecastingperiod_pass is None else forecastingperiod_pass
    forecastingperiod = int(forecastingperiod)
    printscreen1 = bool(plot)
    weight_type1, _ = ensemble_weight_rule(fopts.weight_type1 if weight_type1_pass is None else weight_type1_pass)

    nTop = max(topmodels1)
    WISC_hash = np.full(nTop, np.nan)  # WISC of the calibration period, for weight codes 2 and 3

    # rows [model, area, date number, value]
    RMSECSS, MSECSS, MAECSS, PICSS, MISCSS, WISCSS = [], [], [], [], [], []
    RMSEFSS, MSEFSS, MAEFSS, PIFSS, MISFSS, WISFSS = [], [], [], [], [], []
    scoresByHorizon = []
    AICc_rank1 = []
    relativelik_rank1 = []
    datalatest2 = None
    data1 = None
    data2 = None
    scored = getperformance == 1 and forecastingperiod > 0

    if printscreen1:
        import matplotlib.pyplot as plt

        plt.close("all")
        fs = GetAdjustedFontSize()
        fig10 = plt.figure(10, figsize=(6.4 * cols, 4.4 * rows))
        fig11 = plt.figure(11, figsize=(6.4 * cols, 4.4 * rows))

    for cc1, rankx in enumerate(topmodels1, start=1):

        S = load_ranked(names, rankx, committed=committed)
        if method1 == 0 and dist1 == 2 and "dispersion" not in (S.get("bootstrapDiagnostics") or {}):
            subepidemicWarning(
                "SubEpiPredict:LegacyDispersion",
                "Rank %d uses its saved legacy factor. Refit to use Pearson dispersion.", rankx,
            )
        npatches = S.npatches
        onset_thr = S.onset_thr
        flag1 = S.flag1
        Phatss = S.Phatss
        data1 = S.data1
        timelags = S.timelags
        nfit = len(data1)
        dates = forecast_dates(datevecfirst1, timelags, DT, nfit, forecastingperiod, caddate1)
        if cc1 == 1 and scored:
            data2 = _forecast_observations(cumulative1, cadtemporal, caddisease, datatype, cadregion, DT,
                                           datevecfirst1, datevecend1, dates, nfit, S.outbreak1, input_dir)
            if not data2.size:
                subepidemicWarning("SubEpiPredict:NoForecastObservations",
                                   "The verification snapshot ends before the first target. Issuing the forecast without scores.")
                getperformance = 0
                scored = False
        if cc1 == 1:
            # Do not leave an empty forecast directory when verification fails.
            archive = RunExport(output_dir, "forecast", committed.runId)
            exports = OutputNames(opts, outbreakx, caddate1, archive.folder)
        rank1 = S.rank1
        outbreak1 = S.outbreak1
        factor1 = S.factor1
        M = S.M

        AICc_rank1.append([rank1, S.AICc_best])
        relativelik_rank1.append([rank1, S.relativelik_i[rankx - 1]])

        d_hat = 1

        timevect = data1[:, 0]
        timevect2 = np.arange(0, S.t_window[-1] + forecastingperiod, dtype=float)

        cols1 = []
        cols2 = []
        components = [[] for _ in range(npatches)]

        nSimulationsSkipped = 0  # refits left out because their curve could not be simulated
        firstSkipMessage = ""

        # <======================================================================================>
        # <== generate forecast curves from each bootstrap realization ==========================>
        # <======================================================================================>
        for realization in range(M):
            rs_hat = Phatss[realization, 0:npatches]
            ps_hat = Phatss[realization, npatches : 2 * npatches]
            as_hat = Phatss[realization, 2 * npatches : 3 * npatches]
            Ks_hat = Phatss[realization, 3 * npatches : 4 * npatches]

            if method1 == 3 or method1 == 4:
                factor1 = Phatss[realization, -2]
            elif method1 == 5:
                factor1 = Phatss[realization, -2]
                d_hat = Phatss[realization, -1]

            # A refit whose curve cannot be integrated over the forecast period
            # is left out and counted.
            simulated, x, totinc, patchIncidence, skipMessage = subepidemicSimulateRefit(
                timevect2, data1[0, 1], npatches, onset_fixed, onset_thr, flag1, rs_hat, ps_hat, as_hat, Ks_hat
            )
            if not simulated:
                nSimulationsSkipped += 1
                if not firstSkipMessage:
                    firstSkipMessage = "refit %d: %s" % (realization + 1, skipMessage)
                continue

            for j in range(npatches):
                components[j].append(patchIncidence[:, j])

            cols1.append(totinc)
            forecast_rng = _stage_rng(fitSettings.rngSeed, "forecast", rankx, realization)
            forecasts2 = AddPoissonError(np.cumsum(totinc), 20, dist1, factor1, d_hat, forecast_rng)
            cols2.append(forecasts2)

        nForecastCurves = len(cols1)

        # none skipped: nothing; all skipped or too many: error; otherwise a warning
        subepidemicSkippedRefits("Forecast", rank1, nSimulationsSkipped, M, firstSkipMessage, fitSettings)

        curvesforecasts1 = np.column_stack(cols1)
        curvesforecasts2 = np.hstack(cols2)

        quantilesc, quantilesf, _ = computeQuantiles(data1, curvesforecasts2, forecastingperiod)

        # Exporting the quantile forecasts
        _write_forecast_quantiles(exports.csv("quantile-ranked(%s)" % num2str(rank1), forecastingperiod),
                                  DT, dates, quantilesc, quantilesf)

        # compute doubling times
        seq_doublingtimes, param_doubling = _doubling_summary(curvesforecasts1, DT, M)

        # <=============================================================================================>
        # <============================== Save file with doubling time estimates =======================>
        # <=============================================================================================>
        writetable(exports.csv("doublingTimes-ranked(%s)" % num2str(rank1), forecastingperiod),
                   seq_doublingtimes, DOUBLING_NAMES)  # fmt: skip

        if printscreen1:
            ax = fig10.add_subplot(rows, cols, cc1)
            for j in range(npatches):
                plot_curves(ax, timevect2, np.column_stack(components[j]), COMPONENT_COLORS[j % 7])
            plot_curves(ax, timevect2, curvesforecasts1, GRAY7)
            ax.set_title("%s Ranked Model" % num2ordinal(rank1), fontsize=fs, fontweight="bold")
            ax.plot(data1[:, 0], data1[:, 1], "ko", markerfacecolor="none", markeredgewidth=1.5)
            top = float(np.max(data1[:, 1])) * 2
            ax.set_xlim(0, len(timevect2) - 1)
            ax.set_ylim(0, top)
            ax.plot([timevect[-1], timevect[-1]], [0, top], "k--", linewidth=2)
            date_ticks(ax, datevecfirst1, timelags, DT, len(timevect2))
            ax.set_ylabel("%s %s" % (caddisease, datatype), fontsize=fs)
            ax.tick_params(axis="y", labelsize=fs - 3)
            fig10.set_facecolor("white")

        median2 = quantile(curvesforecasts2, 0.5, axis=1)
        model_median = np.median(curvesforecasts1, axis=1)
        point_forecast = _clip0(median2)
        predictive_mean = _predictive_mean(curvesforecasts2)
        LB1 = quantile(curvesforecasts2, 0.025, axis=1)
        LB1 = _clip0(LB1)
        UB1 = quantile(curvesforecasts2, 0.975, axis=1)
        UB1 = _clip0(UB1)

        ax11 = None
        if printscreen1:
            ax11 = fig11.add_subplot(rows, cols, cc1)
            _interval_panel(ax11, timevect2, LB1, UB1, point_forecast, data1, timevect[-1], fs,
                            targets=data2 if scored else ())
            date_ticks(ax11, datevecfirst1, timelags, DT, len(timevect2))
            ax11.set_ylabel("%s %s" % (caddisease, datatype), fontsize=fs)
            ax11.set_title("%s Ranked Model" % num2ordinal(rank1), fontsize=fs, fontweight="bold")
            fig11.set_facecolor("white")

        # save forecast realizations of the model
        save_mat(
            exports.forecast_mat(forecastingperiod, rankx),
            dict(curvesforecasts1=curvesforecasts1, curvesforecasts2=curvesforecasts2, datevecfirst1=datevecfirst1,
                 datevecend1=datevecend1, timevect2=timevect2, timelags=timelags, cadtemporal=cadtemporal,
                 nSimulationsSkipped=nSimulationsSkipped, nForecastCurves=nForecastCurves,
                 fitRunId=committed.runId, forecastExportId=archive.folder.name, rank1=rankx),
        )  # fmt: skip

        # <=========================================================================================>
        # <================================ Load forecast period data ==============================>
        # <=========================================================================================>
        if scored:
            times2 = data1[-1, 0] + 1 + np.arange(forecastingperiod)
            if ax11 is not None:
                ax11.plot(times2, data2, "ro", markerfacecolor="none", markeredgewidth=1.5)
            observed = np.concatenate([data1[:, 1], data2])
            datalatest2 = np.vstack([data1, np.column_stack([times2, data2])])
        else:
            observed = np.concatenate([data1[:, 1], np.full(forecastingperiod, np.nan)])
            datalatest2 = data1

        rankedFile = exports.csv("ranked(%s)" % num2str(rank1), forecastingperiod)
        _write_forecast_table(rankedFile, DT, dates, observed, median2, LB1, UB1, model_median, predictive_mean)

        # <=============================================================================================>
        # <================================== Performance metrics ======================================>
        # <=============================================================================================>
        horizonScored = forecastingperiod * getperformance
        (RMSECS_model1, MSECS_model1, MAECS_model1, PICS_model1, MISCS_model1, RMSEFS_model1, MSEFS_model1,
         MAEFS_model1, PIFS_model1, MISFS_model1) = computeforecastperformance(
            data1, datalatest2, point_forecast, curvesforecasts2, horizonScored
        )  # fmt: skip
        WISC, WISFS, _, _ = computeWIS(data1, datalatest2, curvesforecasts2, horizonScored)

        # WISC of the model, for the weights of the ensemble (weight_type1 = 2)
        WISC_hash[rankx - 1] = WISC

        key = [rankx, outbreakx, dates[nfit - 1]]
        RMSECSS.append(key + [RMSECS_model1])
        MSECSS.append(key + [MSECS_model1])
        MAECSS.append(key + [MAECS_model1])
        PICSS.append(key + [PICS_model1])
        MISCSS.append(key + [MISCS_model1])
        WISCSS.append(key + [WISC])

        if scored:
            RMSEFSS.append(key + [RMSEFS_model1[-1, -1]])
            MSEFSS.append(key + [MSEFS_model1[-1, -1]])
            MAEFSS.append(key + [MAEFS_model1[-1, -1]])
            PIFSS.append(key + [PIFS_model1[-1, -1]])
            MISFSS.append(key + [MISFS_model1[-1, -1]])
            WISFSS.append(key + [WISFS[-1, -1]])
            # scores at every horizon (ranked model rankx)
            score_rows = slice(data1.shape[0], data1.shape[0] + forecastingperiod)
            scoresByHorizon.append(
                np.column_stack([np.full(forecastingperiod, rankx), MAEFS_model1[:, 0], MAEFS_model1[:, 1],
                                 MSEFS_model1[:, 1], PIFS_model1[:, 1], WISFS[:, 1],
                                 _scores_at_lead(quantilesf, datalatest2[score_rows, 1],
                                         point_forecast[score_rows])])
            )  # fmt: skip

        # <=============================================================================================>
        # <============= Construct ensemble model with the top-ranked models 1 to rankx ================>
        # <=============================================================================================>
        if rankx > 1:
            (RMSECS_model1, MSECS_model1, MAECS_model1, PICS_model1, MISCS_model1, WISC, RMSEFS_model1,
             MSEFS_model1, MAEFS_model1, PIFS_model1, MISFS_model1, WISFS, forecast1, quantilesc,
             quantilesf, ensemble_point) = getensemblesubepidemicmodels(
                cumulative1, cadfilename2, datevecfirst1, npatches_fixed, onset_fixed, smoothfactor1, outbreakx,
                cadregion, caddate1, caddisease, datatype, flag1, method1, dist1, calibrationperiod1,
                list(range(1, rankx + 1)), forecastingperiod, getperformance, weight_type1, WISC_hash, None,
                printscreen1, ensemblePanelGrid, input_dir=input_dir, output_dir=output_dir, return_point_median=True,
                verified_observations=data2, _expected_run_id=committed.runId, _export_dir=archive.folder,
            )  # fmt: skip

            key = [100 + rankx, outbreakx, dates[nfit - 1]]
            RMSECSS.append(key + [RMSECS_model1])
            MSECSS.append(key + [MSECS_model1])
            MAECSS.append(key + [MAECS_model1])
            PICSS.append(key + [PICS_model1])
            MISCSS.append(key + [MISCS_model1])
            WISCSS.append(key + [WISC])

            if scored:
                RMSEFSS.append(key + [RMSEFS_model1[-1, -1]])
                MSEFSS.append(key + [MSEFS_model1[-1, -1]])
                MAEFSS.append(key + [MAEFS_model1[-1, -1]])
                PIFSS.append(key + [PIFS_model1[-1, -1]])
                MISFSS.append(key + [MISFS_model1[-1, -1]])
                WISFSS.append(key + [WISFS[-1, -1]])
                # scores at every horizon (Ensemble(rankx))
                score_rows = slice(data1.shape[0], data1.shape[0] + forecastingperiod)
                scoresByHorizon.append(
                    np.column_stack([np.full(forecastingperiod, 100 + rankx), MAEFS_model1[:, 0],
                                     MAEFS_model1[:, 1], MSEFS_model1[:, 1], PIFS_model1[:, 1], WISFS[:, 1],
                                     _scores_at_lead(quantilesf, datalatest2[score_rows, 1], ensemble_point)])
                )  # fmt: skip

    if deletetempfiles:  # delete the Forecast..mat files after use
        for j in topmodels1:
            try:
                os.remove(exports.forecast_mat(forecastingperiod, j))
            except OSError:
                pass

    if printscreen1:
        for fig in (fig10, fig11, plt.figure(500) if len(topmodels1) > 1 else None):
            if fig is not None:
                try:
                    fig.tight_layout()
                except Exception:
                    pass

    def table(rows_):
        return np.array(rows_, dtype=float).reshape(-1, 4)

    MAECSS, MSECSS, PICSS, WISCSS = table(MAECSS), table(MSECSS), table(PICSS), table(WISCSS)
    MAEFSS, MSEFSS, PIFSS, WISFSS = table(MAEFSS), table(MSEFSS), table(PIFSS), table(WISFSS)
    AICc_rank1 = np.array(AICc_rank1, dtype=float).reshape(-1, 2)
    relativelik_rank1 = np.array(relativelik_rank1, dtype=float).reshape(-1, 2)
    ranks = np.array(topmodels1, dtype=float)

    # <=============================================================================================>
    # <=================== Plot forecasting performance metrics of the top-ranked models ===========>
    # <=============================================================================================>
    if scored:
        index1 = np.flatnonzero(MAEFSS[:, 0] >= 100)
        index2 = np.flatnonzero(MAEFSS[:, 0] < 100)

        if printscreen1:
            _score_figure(400, MAEFSS[index2, 0], [MAEFSS[index2, 3], MSEFSS[index2, 3], PIFSS[index2, 3],
                                                    WISFSS[index2, 3]], r"$i_{th}$Ranked Model")  # fmt: skip

        # <=========================================================================================>
        # <============= Save file with top-ranked models' forecasting performance metrics =========>
        # <=========================================================================================>
        performanceTop = np.column_stack([ranks, MAEFSS[index2, 3], MSEFSS[index2, 3], PIFSS[index2, 3],
                                          WISFSS[index2, 3], AICc_rank1[:, 1], relativelik_rank1[:, 1]])  # fmt: skip
        writetable(exports.csv("performance-forecasting-topRanked", forecastingperiod), performanceTop,
                   ["i_th-ranked model", "MAE", "MSE", "Coverage 95%PI", "WIS", "AICc", "RelativeLikelihood"])  # fmt: skip

        sizes = 1 + np.arange(1, index1.size + 1, dtype=float)
        if index1.size and printscreen1:
            _score_figure(401, sizes, [MAEFSS[index1, 3], MSEFSS[index1, 3], PIFSS[index1, 3], WISFSS[index1, 3]],
                          "Ensemble(i) model")  # fmt: skip

        # <=========================================================================================>
        # <================= Save file with ensemble forecasting performance metrics ===============>
        # <=========================================================================================>
        performanceEns = np.column_stack([sizes, MAEFSS[index1, 3], MSEFSS[index1, 3], PIFSS[index1, 3],
                                          WISFSS[index1, 3]])  # fmt: skip
        writetable(exports.csv("performance-forecasting-Ensemble", forecastingperiod, weight_type1), performanceEns,
                   ["Ensemble(i) model", "MAE", "MSE", "Coverage 95%PI", "WIS"])  # fmt: skip

        # <=========================================================================================>
        # <=================== Baseline forecast, and scores at every horizon ======================>
        # <=========================================================================================>
        # A model forecast means little without a reference. The baseline is the
        # mean of the last observations, repeated over the forecast period, with
        # an interval from the errors that rule made earlier in the same series.
        baselineWindow = fitSettings.baselineWindow
        if baselineWindow is None:
            baselineWindow = 7 if DT == 1 else 1  # daily data: one week; otherwise the last observation
        baseline = subepidemicBaselineForecast(data1[:, 1], forecastingperiod, baselineWindow)
        baselineCurves1 = np.concatenate([data1[:, 1], baseline.point]).reshape(-1, 1)
        baselineCurves2 = np.vstack([np.tile(data1[:, 1].reshape(-1, 1), (1, baseline.samples.shape[1])),
                                     baseline.samples])  # fmt: skip
        r = computeforecastperformance(data1, datalatest2, baselineCurves1, baselineCurves2, forecastingperiod)
        MSEFS_base, MAEFS_base, PIFS_base = r[6], r[7], r[8].copy()
        score_rows = slice(data1.shape[0], data1.shape[0] + forecastingperiod)
        if np.all(np.isfinite(baseline.samples)):
            _, WISFS_base, _, quantilesfBase = computeWIS(data1, datalatest2, baselineCurves2, forecastingperiod)
        else:
            WISFS_base = np.column_stack([np.arange(1, forecastingperiod + 1), np.full(forecastingperiod, np.nan)])
            PIFS_base[:, 1] = np.nan
            quantilesfBase = np.full((forecastingperiod, 23), np.nan)
            subepidemicWarning(
                "SubEpiPredict:BaselineWithoutInterval",
                "The calibration series is too short to give the flat baseline an interval at every horizon "
                "(%d observations, window %d, horizon %d). Its MAE and MSE are reported; its WIS and coverage "
                "are not.",
                data1.shape[0], baseline.window, forecastingperiod,
            )  # fmt: skip
        baseRows = np.column_stack([np.zeros(forecastingperiod), MAEFS_base[:, 0], MAEFS_base[:, 1],
                                    MSEFS_base[:, 1], PIFS_base[:, 1], WISFS_base[:, 1],
                              _scores_at_lead(quantilesfBase, datalatest2[score_rows, 1], baseline.point)])  # fmt: skip
        scoresAll = np.vstack([baseRows] + scoresByHorizon)
        scoresAll = scoresAll[np.lexsort((scoresAll[:, 1], scoresAll[:, 0])), :]  # sortrows(...,[1 2])
        wis_at_lead, abs_error, coverage = scoresAll[:, 6:9].T
        scoresAll = scoresAll[:, :6]
        denominator = WISFS_base[scoresAll[:, 1].astype(int) - 1, 1]
        relativeWIS = scoresAll[:, 5] / np.where(denominator > 0, denominator, np.nan)
        scoresByHorizonOut = np.column_stack([scoresAll, relativeWIS])
        writetable(exports.csv("performance-forecasting-byHorizon", forecastingperiod, weight_type1),
                   np.column_stack([scoresByHorizonOut, np.full(len(scoresByHorizonOut), baseline.window), wis_at_lead, scoresAll[:, 5],
                              abs_error, scoresAll[:, 2], abs_error**2, scoresAll[:, 3], coverage, scoresAll[:, 4]]),
                   ["model", "horizon", "MAE", "MSE", "Coverage 95%PI", "WIS", "WIS relative to baseline", "baseline_window", "WIS_at_lead", "WIS_through_lead",
                    "absolute_error_at_lead", "MAE_through_lead", "squared_error_at_lead", "MSE_through_lead", "coverage95_pct_at_lead", "coverage95_pct_through_lead"])  # fmt: skip
        performanceBaseline = np.array([MAEFS_base[-1, 1], MSEFS_base[-1, 1], PIFS_base[-1, 1], WISFS_base[-1, 1]])

        if include_lead_scores:
            scoresByHorizonOut = np.column_stack([scoresByHorizonOut, wis_at_lead, coverage])

        if verbose:
            rowsEnd = scoresByHorizonOut[scoresByHorizonOut[:, 1] == forecastingperiod, :]
            print(
                "\nForecast scores over %d time unit(s). Baseline: flat at %.6g, the mean of the last %d observation(s)."
                % (forecastingperiod, baseline.level, baseline.window)
            )
            print("  %-14s %10s %10s %10s %14s" % ("model", "MAE", "coverage", "WIS", "WIS/baseline"))
            for row in rowsEnd:
                if row[0] == 0:
                    modelLabel = "baseline"
                elif row[0] > 100:
                    modelLabel = "Ensemble(%d)" % (row[0] - 100)
                else:
                    modelLabel = "ranked %d" % row[0]
                print("  %-14s %10.2f %10.1f %10.2f %14.2f" % (modelLabel, row[2], row[4], row[5], row[6]))
            print(
                "  (scores of every horizon from 1 to %d are in the file performance-forecasting-byHorizon-... in %s)"
                % (forecastingperiod, output_dir)
            )
    elif getperformance == 1:
        performanceTop = np.zeros((0, 7))

    # <=============================================================================================>
    # <============= Save file with top-ranked models' calibration performance metrics =============>
    # <=============================================================================================>
    index2 = np.flatnonzero(MAECSS[:, 0] < 100)
    performanceC = np.column_stack([ranks, MAECSS[index2, 3], MSECSS[index2, 3], PICSS[index2, 3], WISCSS[index2, 3]])
    writetable(exports.csv("performance-calibration-topRanked"), performanceC,
               ["i_th-ranked model", "MAE", "MSE", "Coverage 95%PI", "WIS"])  # fmt: skip

    # <=============================================================================================>
    # <================= Save file with ensemble calibration performance metrics ===================>
    # <=============================================================================================>
    index1 = np.flatnonzero(MAECSS[:, 0] > 100)
    performanceEnsC = np.column_stack([MAECSS[index1, 0] - 100, MAECSS[index1, 3], MSECSS[index1, 3],
                                       PICSS[index1, 3], WISCSS[index1, 3]])  # fmt: skip
    writetable(exports.csv("performance-calibration-Ensemble", forecastingperiod, weight_type1), performanceEnsC,
               ["Ensemble(i) model", "MAE", "MSE", "Coverage 95%PI", "WIS"])  # fmt: skip

    # List the toolbox's warnings of this run once more.
    if verbose:
        subepidemicWarningLog("summary", "plotForecast_subepidemicFramework")

    retire = [] if scored else [
        names.csv("performance-forecasting-topRanked", forecastingperiod),
        names.csv("performance-forecasting-Ensemble", forecastingperiod, weight_type1),
        names.csv("performance-forecasting-byHorizon", forecastingperiod, weight_type1),
    ]
    if deletetempfiles:
        retire.extend(names.forecast_mat(forecastingperiod, j) for j in topmodels1)
    # Record source type and snapshot names without exporting a user's local path.
    def snapshot_name(stamp):
        return data_file_name(cumulative1, cadtemporal, caddisease, datatype, cadregion, stamp)

    path = archive.publish(retire=retire, area=outbreakx, origin=caddate1, horizon=forecastingperiod,
                           inputSource="bundled" if is_example_dir(input_dir) else "local",
                           calibrationFile=snapshot_name(caddate1),
                           verificationFile=snapshot_name(datestr(datenum(datevecend1))) if scored else None,
                           calibrationperiod1=calibrationperiod1, weight_type1=weight_type1,
                           calibrationDistribution="predictive draws", scored=bool(scored),
                           ranks=topmodels1, verificationDate=datevecend1, settings=fitSettings)
    if _archive_paths is not None:
        _archive_paths.append(path)
    if verbose:
        print("Forecast archive:", path)
    return performanceTop, performanceEns, performanceBaseline, scoresByHorizonOut


def _score_figure(number, x, columns, xlabel):
    """2-by-2 figure of MAE, MSE, coverage and WIS against the model."""
    import matplotlib.pyplot as plt

    fig = plt.figure(number, figsize=(10, 7.5))
    fig.clf()
    for k, (values, label) in enumerate(zip(columns, ["MAE", "MSE", "Coverage of the 95% PI", "WIS"])):
        ax = fig.add_subplot(2, 2, k + 1)
        ax.plot(x, values, "k-o", linewidth=2)
        ax.set_xlabel(xlabel, fontsize=13)
        ax.set_ylabel(label, fontsize=13)
        ax.tick_params(labelsize=11)
    fig.set_facecolor("white")
    fig.tight_layout()
