"""Rolling-origin evaluation: fit and forecast from a list of dates and score
every horizon.

Ports of ``subepidemicRollingForecast.m`` and ``subepidemicRollingSummary.m``.
"""

from __future__ import annotations

import contextlib
import glob
import io
import math
import os
import shutil
import time
import warnings

import numpy as np

from .weight_rules import ensemble_weight_rule

from .errors import SubEpiPredictError, SubEpiPredictWarning, subepidemicWarningLog
from .forecast import plotForecast_subepidemicFramework
from ._exports import RunExport
from ._fit_records import _marker, verified_fit
from .io import OutputNames, check_snapshot, snapshot_rows, writetable
from .optionsets import options as default_options
from .optionsets import options_forecast as default_options_forecast
from .optionsets import resolve_options
from .runners import Run_Fit_subepidemicFramework
from .settings import resolve_fit_settings
from .utils import (
    Struct, cadtemporal_of, data_file_name, datenum, datestr, datevec, find_input_file,
    is_example_dir, load_matrix, mat2str, select_input_dir,
)

SUMMARY_COLUMNS = [
    "model", "horizon", "dates", "MAE", "Coverage 95%PI", "WIS", "WIS relative to baseline (ratio of means)",
    "WIS relative to baseline (typical ratio)", "share of dates better than baseline",
    "MAE relative to baseline (ratio of means)", "WIS at this step", "WIS at this step relative to baseline",
    "Coverage 95%PI at this step",
    "dates_WIS_at_lead", "dates_WIS_relative_at_lead", "dates_coverage95_at_lead",
]  # fmt: skip

SCORES_COLUMNS = [
    "date number", "model", "horizon", "MAE", "MSE", "Coverage 95%PI", "WIS", "WIS of the baseline",
    "WIS_at_lead", "coverage95_pct_at_lead",
]

STATUS_COLUMNS = ["date number", "data rows", "input file (1 written, 2 existing, 3 existing and different)",
                  "fit (0 skipped/failed, 1 new, 2 reused)", "scored", "kinds of warning", "seconds"]  # fmt: skip


def subepidemicRollingSummary(scores, horizon):
    """Average forecast scores over dates, by model and horizon.

    Port of ``subepidemicRollingSummary.m``.

    ``scores``   one row per date, model and horizon, as collected by
                 :func:`subepidemicRollingForecast` (``R.scores``): date
                 number, model, horizon, MAE, MSE, coverage of the 95% PI (%),
                 WIS, WIS of the baseline, WIS at h and coverage at h (%).
                 Model 0 is the baseline. Columns 4 to 8 use the first h
                 observations. Columns 9 and 10 need only the target at h.
    ``horizon``  the largest horizon

    Returns ``(summary, columns)``. One row per model and horizon; columns
    (numbered from 1): 1 model; 2 horizon h; 3 dates with MAE through h;
    4 MAE over the first h time units, mean over the dates; 5 coverage of the
    95% PI over the first h time units (%); 6 WIS over the first h time units;
    7 WIS relative to the baseline, ratio of means; 8 the same, typical ratio
    (geometric mean over the dates of the ratio); 9 share of dates on which
    the model's WIS is below the baseline's (a tie counts half); 10 MAE
    relative to the baseline, ratio of means; 11 WIS at step h alone; 12 WIS
    at step h alone relative to the baseline; 13 coverage at step h alone.

    Columns 14 to 16 count dates with WIS at h, dates paired with a
    baseline WIS at h and dates with coverage at h. A row with only direct
    scores has zero complete dates and missing through-horizon scores.

    Legacy eight-column scores return 13 columns. They can only recover
    single steps from consecutive finite cumulative averages.
    """
    scores = np.asarray(scores, dtype=float)
    if scores.ndim == 1:
        scores = scores.reshape(-1, 10 if scores.size == 10 else 8)
    if scores.ndim != 2 or scores.shape[1] not in (8, 10):
        raise ValueError("Expected 8 legacy or 10 current rolling score columns.")
    direct = scores.shape[1] == 10
    columns = list(SUMMARY_COLUMNS if direct else SUMMARY_COLUMNS[:13])
    summary = np.zeros((0, len(columns)))
    if scores.size == 0:
        return summary, columns
    horizon = int(horizon)
    dates = np.unique(scores[:, 0])
    models = np.unique(scores[:, 1])
    nDates = dates.size

    # Align the baseline by origin and lead, even if some models have missing rows.
    def model_scores(model):
        values = np.full((5, nDates, horizon), np.nan)
        rows = scores[(scores[:, 1] == model) & (scores[:, 2] >= 1) & (scores[:, 2] <= horizon)]
        date = np.searchsorted(dates, rows[:, 0])
        lead = rows[:, 2].astype(int) - 1
        values[:3, date, lead] = rows[:, [3, 5, 6]].T
        if direct:
            # A missing earlier outcome invalidates the average, not this lead.
            values[3:, date, lead] = rows[:, 8:10].T
        else:
            steps = np.arange(1, horizon + 1)
            for dest, src in ((3, 2), (4, 1)):
                totals = values[src] * steps
                values[dest] = np.diff(totals, axis=1, prepend=0.0)
        return values

    baseline = model_scores(0)
    maeB, _, wisB, wisStepB, _ = baseline
    rows = []
    for model in models:
        maeM, covM, wisM, wisStep, covStep = baseline if model == 0 else model_scores(model)
        for h in range(horizon):
            have = np.isfinite(maeM[:, h])
            haveStep = np.isfinite(wisStep[:, h])
            haveCovStep = np.isfinite(covStep[:, h])
            if not (have.any() or (direct and (haveStep.any() or haveCovStep.any()))):
                continue
            row = np.full(len(columns), np.nan)
            row[:3] = model, h + 1, have.sum()
            if have.any():
                row[3] = np.mean(maeM[have, h])
            haveCov = np.isfinite(covM[:, h])
            if np.any(haveCov):
                row[4] = np.mean(covM[haveCov, h])
            haveWIS = np.isfinite(wisM[:, h])
            if np.any(haveWIS):
                row[5] = np.mean(wisM[haveWIS, h])
            both = haveWIS & np.isfinite(wisB[:, h])
            if np.any(both):
                if np.sum(wisB[both, h]) > 0:
                    row[6] = np.sum(wisM[both, h]) / np.sum(wisB[both, h])
                positive = both & (wisM[:, h] > 0) & (wisB[:, h] > 0)
                if np.any(positive):
                    row[7] = math.exp(np.mean(np.log(wisM[positive, h] / wisB[positive, h])))
                if model != 0:
                    row[8] = (
                        np.sum(wisM[both, h] < wisB[both, h]) + 0.5 * np.sum(wisM[both, h] == wisB[both, h])
                    ) / np.sum(both)
            bothMAE = have & np.isfinite(maeB[:, h])
            if np.any(bothMAE) and np.sum(maeB[bothMAE, h]) > 0:
                row[9] = np.sum(maeM[bothMAE, h]) / np.sum(maeB[bothMAE, h])
            if np.any(haveStep):
                row[10] = np.mean(wisStep[haveStep, h])
            bothStep = haveStep & np.isfinite(wisStepB[:, h])
            if np.any(bothStep) and np.sum(wisStepB[bothStep, h]) > 0:
                row[11] = np.sum(wisStep[bothStep, h]) / np.sum(wisStepB[bothStep, h])
            if np.any(haveCovStep):
                row[12] = np.mean(covStep[haveCovStep, h])
            if direct:
                row[13:] = haveStep.sum(), bothStep.sum(), haveCovStep.sum()
            rows.append(row)
    if rows:
        summary = np.vstack(rows)
    return summary, columns


def _parse_dates(forecastDates, *, annual=False):
    """Date numbers of the forecast dates, in increasing order, without repeats."""
    if isinstance(forecastDates, str):
        forecastDates = [forecastDates]
    forecastDates = list(np.asarray(forecastDates, dtype=object).ravel()) if not isinstance(forecastDates, list) else forecastDates
    dateNumbers = []
    for k, item in enumerate(forecastDates, start=1):
        if isinstance(item, str):
            d = item.strip()
            digits = d[0:2] + d[3:5] + d[6:10] if len(d) == 10 else ""
            if len(d) != 10 or d[2] != "-" or d[5] != "-" or not digits.isdigit():
                raise SubEpiPredictError(
                    "SubEpiPredict:RollingInput",
                    "Forecast date %d is '%s'. Dates are written mm-dd-yyyy, e.g. 05-11-2020." % (k, d),
                )
            month, day, year = int(d[0:2]), int(d[3:5]), int(d[6:10])
            try:
                import datetime

                datetime.date(year, month, day)
            except ValueError:
                raise SubEpiPredictError(
                    "SubEpiPredict:RollingInput",
                    "Forecast date %d, '%s', is not a calendar date (dates are written mm-dd-yyyy)." % (k, d),
                ) from None
            dateNumbers.append(datenum(year, month, day))
        else:
            if annual and not float(item).is_integer():
                raise SubEpiPredictError("SubEpiPredict:RollingInput", "Annual origins require whole calendar dates.")
            dateNumbers.append(int(round(float(item))))
    return np.unique(np.array(dateNumbers, dtype=int))


def subepidemicRollingForecast(
    forecastDates,
    forecastingperiod=None,
    outbreakx=None,
    weight_type1=None,
    *args,
    refit=False,
    closeFigures=True,
    quiet=False,
    keepReplaced=True,
    options=None,
    options_forecast=None,
    fit_settings=None,
    input_dir=None,
    output_dir="./output",
    plot=True,
):
    """Fit and forecast from a list of dates and score every horizon.

    Port of ``subepidemicRollingForecast.m``. The function repeats the fit
    (:func:`Run_Fit_subepidemicFramework`) and the scored forecast
    (:func:`plotForecast_subepidemicFramework`) from every date of a list and
    averages the scores of each horizon over the dates, next to the flat
    baseline.

    Parameters
    ----------
    forecastDates : list of dates ``'mm-dd-yyyy'`` (the last date of the data
        used for each fit), or of MATLAB serial date numbers
        (:func:`subepipredict.utils.datenum`)
    forecastingperiod : horizon in time units (None = ``options_forecast``)
    outbreakx : one area, a column of the data file (None = the options)
    weight_type1 : ensemble weights (None = ``options_forecast``)
    refit : False (default): a date whose fit is already in ``output_dir``,
        made with the same B, numstartpoints and topmodelsx, by the same fit
        revision and settings, with unchanged calibration data and a verified
        completion record, is reused. Unverified older fits are rebuilt once.
        True: every date is fitted again.
    closeFigures : True (default): the figures a date opens are closed before
        the next date
    quiet : True: the text of each fit and forecast goes to a log file per
        date in ``output_dir`` (``rolling-log-...txt``) and each date prints a
        few lines
    keepReplaced : True (default): before a date is fitted again, the fit
        files of that date already in ``output_dir`` are copied to
        ``output_dir/replaced-by-rolling/``, unless a copy is there already
    options, options_forecast, fit_settings, input_dir, output_dir, plot :
        as in the drivers

    The MATLAB name-value pairs can also be given as in MATLAB:
    ``subepidemicRollingForecast(dates, 4, 52, -1, 'quiet', True)``.

    Data. The data of every date come from one file: the file of the most
    recent date (``datevecend1``), which also supplies the later observations
    the forecasts are scored against. For a date without its own file, the
    file is written to ``input_dir`` from the first rows of that most recent
    file. A file that already exists is used as it is, and a difference from
    the most recent file is reported. If a bundled example requires new
    snapshots, the run uses a private copy. R.inputDir gives the folder used.

    Returns a Struct ``R``: ``dates``, ``status`` (one row per date, see
    ``statusColumns``), ``notes``, ``scores`` (one row per date, model and
    horizon), ``summary`` (one row per model and horizon,
    :func:`subepidemicRollingSummary`), the column names, ``horizon`` and the
    names of the two files written (``scoresFile``, ``summaryFile``). Model
    codes: 0 baseline, k ranked k, 100+k Ensemble(k).
    """
    # ---------------------------------------------------------------- inputs
    if forecastDates is None or np.size(forecastDates) == 0:
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "Give the forecast dates: a list of 'mm-dd-yyyy' or of serial date numbers.",
        )
    if len(args) % 2 != 0:
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput", "Options are given as name and value pairs, e.g. 'refit',True."
        )
    for k in range(0, len(args), 2):
        name = str(args[k]).lower()
        if name == "refit":
            refit = bool(args[k + 1])
        elif name == "closefigures":
            closeFigures = bool(args[k + 1])
        elif name == "quiet":
            quiet = bool(args[k + 1])
        elif name == "keepreplaced":
            keepReplaced = bool(args[k + 1])
        else:
            raise SubEpiPredictError(
                "SubEpiPredict:RollingInput",
                "Unknown option '%s'. The options are 'refit', 'closeFigures', 'quiet' and 'keepReplaced'."
                % args[k],
            )

    opts = resolve_options(options, default_options)
    fopts = resolve_options(options_forecast, default_options_forecast)
    fitSettings = resolve_fit_settings(fit_settings)

    cumulative1 = opts.cumulative1
    DT = opts.DT
    datevecfirst1 = opts.datevecfirst1
    datevecend1 = opts.datevecend1

    if forecastingperiod is None:
        forecastingperiod = fopts.forecastingperiod
    if outbreakx is None:
        outbreakx = opts.outbreakx
    if weight_type1 is None:
        weight_type1 = fopts.weight_type1
    weight_type1, _ = ensemble_weight_rule(weight_type1)
    if np.size(outbreakx) != 1:
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "Give one area (outbreakx is a single column of the data file); run the function once per area.",
        )
    outbreakx = np.asarray(outbreakx).ravel()[0]
    if not (np.ndim(forecastingperiod) == 0 and forecastingperiod >= 1 and forecastingperiod == round(forecastingperiod)):
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "The forecast horizon must be a whole number of at least 1 (it is %s)." % mat2str(forecastingperiod),
        )
    forecastingperiod = int(forecastingperiod)
    if fopts.getperformance != 1:
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "options_forecast has getperformance = %d. Set it to 1: without it no forecast is scored."
            % fopts.getperformance,
        )
    if DT not in (1, 7, 365):
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "DT = %s in the options; the toolbox reads daily (1), weekly (7) and yearly (365) data." % mat2str(DT),
        )
    cadtemporal = cadtemporal_of(DT)

    def fileName(dateString):
        return data_file_name(cumulative1, cadtemporal, opts.caddisease, opts.datatype, opts.cadregion, dateString)

    dateNumbers = _parse_dates(forecastDates, annual=DT == 365)
    nDates = dateNumbers.size

    # ---------------------------------------------- the most recent data file
    latestName = fileName(datestr(datenum(datevecend1), "mm-dd-yyyy"))
    input_dir = select_input_dir(input_dir)
    latestPath = find_input_file(latestName, input_dir)
    if latestPath is None:
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "The file %s was not found in %s. It is named by datevecend1 in the options and holds the whole "
            "series: the data of every forecast date and the later observations the forecasts are scored against."
            % (latestName, input_dir),
        )
    latest = load_matrix(latestPath)
    if outbreakx < 1 or outbreakx > latest.shape[1] or outbreakx != round(outbreakx):
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "outbreakx = %s, but the data file %s has %d column(s)." % (mat2str(outbreakx), latestName, latest.shape[1]),
        )
    outbreakx = int(outbreakx)
    column = outbreakx - 1
    nLatest = latest.shape[0]

    # number of data rows up to each date; later data needed: rows+1 ... rows+horizon
    firstNumber = datenum(datevecfirst1)
    if DT == 365:
        # Check the entire batch before the first historical snapshot is written.
        rowsAtDate = np.array([snapshot_rows(datevecfirst1, d, DT, origin_error="SubEpiPredict:RollingInput")
                               for d in dateNumbers])
        check_snapshot(datevecfirst1, datevecend1, DT, nLatest, allow_lag=True)
        onGrid = np.ones(nDates, dtype=bool)
        steps = rowsAtDate - 1.0
    else:
        steps = (dateNumbers - firstNumber) / DT
        onGrid = np.abs(steps - np.round(steps)) < 1e-9
        rowsAtDate = np.round(steps).astype(int) + 1
    if np.any(~onGrid):
        k = int(np.flatnonzero(~onGrid)[0])
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "Forecast date %s is not one of the dates of the series: the series starts on %s and has one value "
            "every %d days. The nearest dates of the series are %s and %s."
            % (datestr(dateNumbers[k]), datestr(firstNumber), DT,
               datestr(firstNumber + int(math.floor(steps[k])) * DT), datestr(firstNumber + int(math.ceil(steps[k])) * DT)),
        )  # fmt: skip
    if np.any(rowsAtDate < 1):
        k = int(np.flatnonzero(rowsAtDate < 1)[0])
        raise SubEpiPredictError(
            "SubEpiPredict:RollingInput",
            "Forecast date %s is before the first date of the series (%s)."
            % (datestr(dateNumbers[k]), datestr(firstNumber)),
        )

    # status columns: 1 date number, 2 data rows, 3 input file (1 written, 2 existing and equal to the
    # most recent file, 3 existing and different), 4 fit (1 new, 2 reused), 5 scored (1/0), 6 warnings, 7 seconds
    status = np.column_stack([dateNumbers, rowsAtDate, np.full((nDates, 2), np.nan), np.zeros((nDates, 2)),
                              np.full(nDates, np.nan)]).astype(float)  # fmt: skip
    notes = ["" for _ in range(nDates)]
    print(
        "\nRolling forecasts: %d date(s) from %s to %s, horizon %d, area %d, %s %s %s (%s)."
        % (nDates, datestr(dateNumbers[0]), datestr(dateNumbers[-1]), forecastingperiod, outbreakx, cadtemporal,
           opts.caddisease, opts.datatype, opts.cadregion)
    )  # fmt: skip

    os.makedirs(output_dir, exist_ok=True)
    archive = RunExport(output_dir, "rolling")
    # Derive missing origins only from the selected series. Keep bundled
    # examples read-only, even when they were selected automatically.
    bundled = is_example_dir(input_dir)
    if bundled:
        requested = {fileName(datestr(day)) for day in dateNumbers}
        if any(find_input_file(name, input_dir) is None for name in requested):
            staging = archive.folder / "input"
            staging.mkdir()
            for name in requested | {latestName}:
                source = find_input_file(name, input_dir)
                if source is not None:
                    shutil.copyfile(source, staging / name)
            input_dir = staging
    forecast_paths = []
    scores = np.zeros((0, len(SCORES_COLUMNS)))

    for k in range(nDates):
        dateString = datestr(dateNumbers[k])
        timeStart = time.time()
        print("\n===== Rolling forecast %d of %d: data to %s =====" % (k + 1, nDates, dateString))

        # ---- later data
        if rowsAtDate[k] + forecastingperiod > nLatest:
            notes[k] = "skipped: the forecast needs data up to row %d and %s has %d rows" % (
                rowsAtDate[k] + forecastingperiod, latestName, nLatest,
            )  # fmt: skip
            warnings.warn(SubEpiPredictWarning(
                "SubEpiPredict:RollingDateSkipped", "Forecast date %s %s." % (dateString, notes[k])), stacklevel=2)  # fmt: skip
            continue

        # ---- input file of this date
        dateName = fileName(dateString)
        datePath = find_input_file(dateName, input_dir)
        if datePath is not None:
            existing = load_matrix(datePath)
            if existing.shape[0] != rowsAtDate[k] or existing.shape[1] != latest.shape[1]:
                notes[k] = (
                    "skipped: the file %s has %d row(s) and %d column(s); a series that starts on %s needs "
                    "%d row(s) on that date and %d column(s)"
                    % (dateName, existing.shape[0], existing.shape[1], datestr(firstNumber), rowsAtDate[k],
                       latest.shape[1])
                )  # fmt: skip
                warnings.warn(SubEpiPredictWarning(
                    "SubEpiPredict:RollingDateSkipped", "Forecast date %s %s." % (dateString, notes[k])), stacklevel=2)  # fmt: skip
                continue
            if np.array_equal(existing[:, column], latest[: rowsAtDate[k], column]):
                status[k, 2] = 2
            else:
                status[k, 2] = 3
                nDifferent = int(np.sum(existing[:, column] != latest[: rowsAtDate[k], column]))
                notes[k] = (
                    "the existing file of this date differs from the most recent file in %d of %d values "
                    "(the fit uses the existing file)" % (nDifferent, rowsAtDate[k])
                )
                print("Data: %s exists and %s." % (dateName, notes[k]))
        else:
            os.makedirs(input_dir, exist_ok=True)
            try:
                with open(os.path.join(input_dir, dateName), "w") as fid:
                    for row in latest[: rowsAtDate[k], :]:
                        fid.write("\t".join("%.15g" % v for v in row) + "\n")
            except OSError:
                raise SubEpiPredictError(
                    "SubEpiPredict:RollingInput",
                    "The file %s could not be written." % os.path.join(input_dir, dateName),
                ) from None
            status[k, 2] = 1
            print("Data: %s written to %s (the first %d rows of %s)." % (dateName, input_dir, rowsAtDate[k], latestName))

        logName = os.path.join(
            archive.folder, "rolling-log-%s-%s-%s-%s-area-%d-%s.txt"
            % (cadtemporal, opts.caddisease, opts.datatype, opts.cadregion, outbreakx, dateString),
        )

        def write_log(text):
            try:
                with open(logName, "w") as fid:
                    fid.write(text)
            except OSError:
                pass

        figuresBefore = None
        if plot:
            import matplotlib.pyplot as plt

            figuresBefore = set(plt.get_fignums())

        status[k, 3] = 0
        try:
            # A matching name alone does not establish that this is the
            # same snapshot or that all ranks were written by the same run.
            names = OutputNames(opts, outbreakx, dateString, output_dir)
            fitName = names.ranked_mat(1)
            run_id = None
            if not refit and os.path.isfile(fitName):
                try:
                    run_id = verified_fit(names, opts, input_dir, settings=fitSettings).runId
                except SubEpiPredictError as reason:
                    print("Fit: saved fit rejected. " + reason.message)

            nWarnings = 0
            consoleText = ""
            if run_id is not None:
                status[k, 3] = 2
                print("Fit: the saved fit of this date is used (give refit=True to fit every date again).")
            else:
                # ---- keep a copy of the fit files this fit replaces
                if keepReplaced:
                    existingFiles = glob.glob(glob.escape(fitName[:-5]) + "*.mat")
                    if os.path.isfile(names.abc_mat()):
                        existingFiles.append(names.abc_mat())
                    if _marker(names).is_file():
                        existingFiles.append(_marker(names))
                    nCopied = 0
                    for path in existingFiles:
                        folder = os.path.join(output_dir, "replaced-by-rolling")
                        os.makedirs(folder, exist_ok=True)
                        copyName = os.path.join(folder, os.path.basename(path))
                        if not os.path.isfile(copyName):
                            shutil.copyfile(path, copyName)
                            nCopied += 1
                    if nCopied > 0:
                        print(
                            "Fit: %d fit file(s) of this date already in %s were copied to %s before the new fit."
                            % (nCopied, output_dir, os.path.join(output_dir, "replaced-by-rolling"))
                        )
                kwargs = dict(options=opts, fit_settings=fitSettings, input_dir=input_dir, output_dir=output_dir,
                              plot=plot)  # fmt: skip
                if quiet:
                    buffer = io.StringIO()
                    with contextlib.redirect_stdout(buffer), warnings.catch_warnings():
                        warnings.simplefilter("always", SubEpiPredictWarning)
                        with contextlib.redirect_stderr(buffer):
                            results = Run_Fit_subepidemicFramework(outbreakx, dateString, **kwargs)
                    consoleText = buffer.getvalue()
                else:
                    results = Run_Fit_subepidemicFramework(outbreakx, dateString, **kwargs)
                nWarnings += len(subepidemicWarningLog("get"))
                outcome, = results.statuses
                del results  # Do not retain all bootstrap arrays while scoring subsequent dates.
                if outcome.area != outbreakx or not outcome.success or not outcome.runId:
                    status[k, 3] = 0
                    status[k, 5] = nWarnings
                    notes[k] = (notes[k] + " skipped: " + (outcome.reason or "no completed fit")).strip()
                    print("Fit: " + notes[k])
                    if quiet:
                        write_log(consoleText)
                    continue
                run_id = outcome.runId
                status[k, 3] = 1
                if quiet:
                    print("Fit: new (%d kind(s) of warning)." % nWarnings)

            # ---- forecast and scores
            kwargs = dict(options=opts, options_forecast=fopts, fit_settings=fitSettings, input_dir=input_dir,
                          output_dir=output_dir, plot=plot, include_lead_scores=True, _expected_run_id=run_id,
                          _archive_paths=forecast_paths)  # fmt: skip
            if quiet:
                buffer = io.StringIO()
                with contextlib.redirect_stdout(buffer), warnings.catch_warnings():
                    warnings.simplefilter("always", SubEpiPredictWarning)
                    with contextlib.redirect_stderr(buffer):
                        _, _, _, byHorizon = plotForecast_subepidemicFramework(
                            outbreakx, dateString, forecastingperiod, weight_type1, **kwargs
                        )
                consoleText += buffer.getvalue()
                write_log(consoleText)
            else:
                _, _, _, byHorizon = plotForecast_subepidemicFramework(
                    outbreakx, dateString, forecastingperiod, weight_type1, **kwargs
                )
            nWarningsForecast = len(subepidemicWarningLog("get"))
            nWarnings += nWarningsForecast
            status[k, 5] = nWarnings
            if quiet:
                scoreText = "no scores"
                if byHorizon.size:
                    rowBase = byHorizon[(byHorizon[:, 0] == 0) & (byHorizon[:, 1] == forecastingperiod), :]
                    rowOne = byHorizon[(byHorizon[:, 0] == 1) & (byHorizon[:, 1] == forecastingperiod), :]
                    if rowBase.size and rowOne.size:
                        scoreText = "WIS over %d time unit(s): ranked 1 %.2f, baseline %.2f, ratio %.2f" % (
                            forecastingperiod, rowOne[0, 5], rowBase[0, 5], rowOne[0, 5] / rowBase[0, 5],
                        )  # fmt: skip
                print(
                    "Forecast: %s (%d kind(s) of warning). %.0f s for this date.\nLog: %s"
                    % (scoreText, nWarningsForecast, time.time() - timeStart, logName)
                )
            if byHorizon.size == 0:
                notes[k] = (notes[k] + " no scores were returned").strip()
            else:
                # WIS of the baseline at the same horizon, next to every row
                baseRows = byHorizon[byHorizon[:, 0] == 0, :]
                baseWIS = np.full(forecastingperiod, np.nan)
                baseWIS[baseRows[:, 1].astype(int) - 1] = baseRows[:, 5]
                scores = np.vstack([
                    scores,
                    np.column_stack([np.full(byHorizon.shape[0], float(dateNumbers[k])), byHorizon[:, :6],
                                     baseWIS[byHorizon[:, 1].astype(int) - 1], byHorizon[:, 7:9]]),
                ])  # fmt: skip
                status[k, 4] = 1
        except Exception as problem:
            # one date that fails does not stop the others
            message = getattr(problem, "message", None) or str(problem)
            notes[k] = "failed: %s" % message
            warnings.warn(SubEpiPredictWarning(
                "SubEpiPredict:RollingDateFailed",
                "Forecast date %s failed and is left out: %s" % (dateString, message)), stacklevel=2)  # fmt: skip

        finally:
            if closeFigures and plot:
                for number in plt.get_fignums():
                    if number not in figuresBefore:
                        plt.close(number)
            status[k, 6] = time.time() - timeStart

    # ----------------------------------------------------------- summary
    summary, summaryColumns = subepidemicRollingSummary(scores, forecastingperiod)

    R = Struct()
    R.dates = [datestr(d) for d in dateNumbers]
    R.status = status
    R.statusColumns = list(STATUS_COLUMNS)
    R.notes = notes
    R.scores = scores
    R.scoresColumns = list(SCORES_COLUMNS)
    R.summary = summary
    R.summaryColumns = summaryColumns
    R.horizon = forecastingperiod
    R.archiveDir = str(archive.folder)
    R.inputDir = os.fspath(input_dir)
    R.forecastDirs = forecast_paths
    metadata = dict(area=outbreakx, dates=R.dates, horizon=forecastingperiod, weight_type1=weight_type1,
                    inputSource="bundled" if bundled else "local", verificationFile=latestName,
                    calibrationperiod1=opts.calibrationperiod1, status=status, notes=notes,
                    forecasts=[os.path.relpath(path, output_dir) for path in forecast_paths])
    R.scoresFile = ""
    R.summaryFile = ""

    nScored = int(np.sum(status[:, 4] == 1))
    if nScored == 0:
        archive.publish(scored=False, **metadata)
        print("\nRolling forecasts: no date was scored.")
        for k in range(nDates):
            print("  %s  %s" % (R.dates[k], notes[k]))
        return R

    # files, named by the first and the last scored date
    fileTag = "onsetfixed-%d-flag1-%d-method-%d-dist-%d-horizon-%d-weight_type-%d-%s-%s-%s-%s-area-%d-%s-to-%s.csv" % (
        opts.onset_fixed, opts.flag1, opts.method1, opts.dist1, forecastingperiod, weight_type1, cadtemporal,
        opts.caddisease, opts.datatype, opts.cadregion, outbreakx, datestr(np.min(scores[:, 0])),
        datestr(np.max(scores[:, 0])),
    )  # fmt: skip
    dv = np.array([datevec(d) for d in scores[:, 0]], dtype=float)
    R.scoresFile = os.path.join(archive.folder, "rolling-forecast-scores-" + fileTag)
    writetable(R.scoresFile, np.column_stack([dv, scores[:, 1:]]),
               ["year", "month", "day"] + SCORES_COLUMNS[1:])
    R.summaryFile = os.path.join(archive.folder, "rolling-forecast-summary-" + fileTag)
    writetable(R.summaryFile, summary, summaryColumns)
    archive.publish(scored=True, **metadata)

    # table on the screen
    if forecastingperiod <= 6:
        shown = list(range(1, forecastingperiod + 1))
    elif DT == 1 and forecastingperiod >= 14:
        shown = sorted(set(list(range(7, forecastingperiod + 1, 7)) + [forecastingperiod]))
    else:
        shown = sorted(set(int(round(v)) for v in np.linspace(1, forecastingperiod, 5)))
    models = np.unique(summary[:, 0])
    print(
        "\nRolling forecasts: %d of %d date(s) scored, %s to %s, horizon %d."
        % (nScored, nDates, R.dates[0], R.dates[-1], forecastingperiod)
    )
    blocks = [
        ("WIS over the first h time units, relative to the baseline (ratio of means; below 1 = better than the baseline)", 7),
        ("The same, typical ratio (geometric mean over the dates)", 8),
        ("Share of dates with a WIS over the first h time units below the baseline's", 9),
        ("WIS at step h alone, relative to the baseline (ratio of means)", 12),
        ("Coverage of the 95% prediction interval over the first h time units (%; nominal 95)", 5),
    ]
    for title, col in blocks:
        print("\n%s" % title)
        print("  %-14s %6s" % (" ", "max n") + "".join(" %8s" % ("h=%d" % h) for h in shown))
        for m in models:
            if m == 0 and col in (7, 8, 9, 12):
                continue
            if m == 0:
                modelLabel = "baseline"
            elif m > 100:
                modelLabel = "Ensemble(%d)" % (m - 100)
            else:
                modelLabel = "ranked %d" % m
            rowsModel = summary[summary[:, 0] == m, :]
            line = "  %-14s %6d" % (modelLabel, int(np.max(rowsModel[:, 14 if col == 12 else 2])))
            for h in shown:
                value = rowsModel[rowsModel[:, 1] == h, col - 1]
                value = float(value[0]) if value.size else float("nan")
                line += (" %8.1f" if col == 5 else " %8.2f") % value
            print(line)
    print("\nFiles: %s\n       %s" % (R.scoresFile, R.summaryFile))
    if np.any(status[:, 4] != 1) or np.any(status[:, 2] == 3):
        print("Notes:")
        for k in range(nDates):
            if notes[k]:
                print("  %s  %s" % (R.dates[k], notes[k]))
    if np.any(status[:, 5] > 0):
        print(
            "Dates with toolbox warnings (see the list printed after each run above): %s"
            % ", ".join(R.dates[k] for k in range(nDates) if status[k, 5] > 0)
        )
    scoredDates = dateNumbers[status[:, 4] == 1]
    if DT == 1 and nScored > 1 and np.all(scoredDates % 7 == scoredDates[0] % 7):
        print(
            "All scored dates fall on the same day of the week: with a weekly reporting cycle in the data, the "
            "scores at a single step h mix the horizon with the day of the week. Compare steps 7 days apart, or "
            "use the scores over the first 7, 14, ... days."
        )
    if nScored < 10:
        print(
            "Only %d date(s): differences between the models and the baseline are weak evidence at this number."
            % nScored
        )
    return R
