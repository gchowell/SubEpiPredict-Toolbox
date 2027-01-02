# SubEpiPredict for Python

**Version 2.3.2+m13** (fit revision `m13`). **Refit analyses saved before m13 or after changing the data or fit settings.** This version includes the `m11` safeguards for reusing fits and enables adaptive multistart optimization and threshold refinement by default.

SubEpiPredict fits overlapping sub-epidemics to an incidence series, ranks the candidate models by AICc, and forecasts from the top-ranked models and their ensembles. A parametric bootstrap captures uncertainty. Python functions follow the MATLAB names and argument order. The [main README](../README.md) covers the shared models, input files and scoring rules.

[Quick start](#quick-start) · [Bundled examples](#choose-a-bundled-example) · [Current figures](#current-us-example) · [Adaptive thresholds](#adaptive-thresholds) · [Reusing fits](#reusing-fits) · [MATLAB to Python](#matlab-to-python) · [Options and settings](#options-and-settings) · [Differences from MATLAB](#differences-from-matlab) · [Tests and validation](#tests-and-validation)

For comparisons with other toolboxes, see [one-subepidemic validation](#one-subepidemic-validation), the [GrowthPredict guide](../docs/single-growth-validation.md) and the [benchmark of issued predictive medians](../docs/point-benchmark/README.md).

## Installation

Python 3.9 or later with NumPy (1.22 or later), SciPy and Matplotlib. No MATLAB toolbox is needed. The port was written and tested with Python 3.13, NumPy 2.5, SciPy 1.18 and Matplotlib 3.11; the reference figures below were also generated with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

Run this command from the repository root.

```bash
python3 -m pip install -e python
```

The editable install (`-e`) leaves the package in the repository, where it finds the example datasets in `ensemble n-subepidemic code v1.0/input`. To use the package without installing it, run Python from the `python` folder.

## Adaptive thresholds

The `m12` search starts with the original grid. The quick start uses `numstartpoints=20` for a standard fit. The first fit without a previous solution gets three times that budget by default.

| Fit setting | Default | Effect |
|---|---|---|
| `adaptiveMultiStart` | `True` | Repeat selected fits before refinement and independently check the winner afterward. |
| `enhancedStarts` | `60` | Draw this many fresh Latin-hypercube points per extra fit, plus the standard initial guess. |
| `adaptiveThreshold` | `True` | Search between grid points around up to three local AICc minima per asynchronous component count greater than one, for up to ten rounds each. |

The extra searches cover each retained zero threshold, the first retained delayed threshold for each component count, local AICc minima and all candidates within six AICc units of the best original fit. A replacement must improve AICc and activate every component during calibration. The final verification uses fresh starts at the winning threshold. The best valid fit stays in the ranking even when the verification raises a warning.

To run the original `m11` grid search, disable **both** switches. Use a separate output folder to keep the default fit available for comparison. Pass the same `output_dir` when forecasting from that fit.

```python
import subepipredict as sp

grid = {"adaptiveMultiStart": False, "adaptiveThreshold": False}
sp.Run_Fit_subepidemicFramework(52, "05-11-2020", fit_settings=grid, output_dir="output-grid")
```

The quick start below requests a two-panel PNG when a local profile is available. To request it on any other asynchronous fit, pass `fit_settings={"plotThresholdSensitivity": True}`. To plot a saved profile, call `sp.plotThresholdSensitivity(fit.screen)` after the quick start, or pass an ABC MAT file or profile CSV. See the [examples and interpretation](../docs/adaptive-threshold.md).

## Quick start

Fit U.S. daily COVID-19 deaths to 11 May 2020 (column 52 of the bundled file) and forecast the next four days, as in the main README.

```python
import subepipredict as sp

opts, forecast, settings = sp.example_settings()
areaColumn, origin = opts.outbreakx, opts.caddate1
runs = sp.Run_Fit_subepidemicFramework(options=opts, fit_settings=settings)
fit = runs[0]
ranked, ensembles, baseline, byHorizon = sp.plotForecast_subepidemicFramework(
    options=opts, options_forecast=forecast, fit_settings=settings)
print(fit.archiveDir)
```

The example fits a single component and screens 74 distinct thresholds for two components before the additional searches. It requests 40 bootstrap refits for each of the four highest-ranked models. This demonstration budget keeps the quick start manageable. Increase `B` and check the stability of interval limits before drawing scientific conclusions. The number of extra searches depends on the data, so runtime can vary. See [parallel runs](#options-and-settings) for an example using worker processes. Results go to `./output` under the current working directory.

### Inspect the winning fit

```python
screen = fit.screen
print("Initial grid winner", screen.coarseRMSES[0])
print("Final winner", fit.RMSES[0])
for row in screen.multiStartDiagnostics:
    if row[0] == 2:
        print(dict(zip(screen.multiStartDiagnosticsColumns, row.tolist())))
```

The ranking rows give the component count, threshold and AICc. The threshold is a cumulative count. The `beforeOnset` and `trialOnset` fields give the last component's activation time on the observation axis. Stage 1 records the extra grid searches, and stage 2 records verification. The intervening threshold search appears in `screen.refinementProfile` and `screen.refinementSummary`. The ABC file preserves these diagnostics.

A stage-2 `stable` value of 0 triggers `SubEpiPredict:UnstableOptimization`. The verification either failed to produce a valid fit, differed by more than 0.1 AICc units, or shifted the last onset by more than half the median observation interval. Inspect the two solutions and compare competing onset estimates before interpreting the result. Agreement checks numerical repeatability and does not establish that the observations uniquely identify the onset.

### Check the forecast

These two checks use the observations and the baseline forecast. They are independent of the estimated growth parameters.

```python
names, forecast = sp.readtable('output/ranked(1)-onsetfixed-0-flag1-1-method-3-dist-3-horizon-4-'
                               'daily-coronavirus-deaths-USA-area-52-05-11-2020.csv')
assert forecast[-4:, names.index('data')].tolist() == [1589, 1735, 1773, 1665]
assert abs(baseline[0] - 63.5) < 1e-8
```

The example below saves the ranking figure before the next plotting call closes it.

```python
import matplotlib.pyplot as plt

sp.plotFit_subepidemicFramework(areaColumn, origin)       # parameter tables and PII
sp.plotRankings_subepidemicFramework(areaColumn, origin)
plt.figure(100).savefig('ranking_profiles.png', dpi=150)
sp.plotReproductionNumber(areaColumn, origin)
```

For optional rolling evaluation across three forecast dates, use a separate output directory.

```python
R = sp.subepidemicRollingForecast(
    ['04-20-2020', '04-27-2020', '05-11-2020'], 4, 52, 'equal',
    options=opts, fit_settings=settings, quiet=True, output_dir="output-rolling")
print(R.archiveDir)
```

### Current U.S. example

These figures come from a Python `m13` run with seed 1. The four highest-ranked models each have two components. See the [ranked estimates](docs/validation/quickstart_python_m13.csv) and [run settings](docs/images/m13/README_figures_info.json).

**Optimization warning.** The independent search at the selected threshold returned AICc 894.605, compared with 890.806 for the retained solution. The difference exceeded the 0.1 tolerance. The toolbox kept the better solution and recorded `verificationStable = false`. Treat the panels as a worked example and check optimization stability before interpreting individual components.

![Four ranked U.S. fits with two component trajectories, their sum and observed deaths](docs/images/m13/ranking_profiles.png)

*The component curves can differ even when their sums are similar. The [model fits and residuals](docs/images/m13/model_fit.png), [rank-one parameter distributions](docs/images/m13/parameters.png) and [AICc rankings](docs/images/m13/rankings.png) show the same run.*

![Local AICc sensitivity to the cumulative activation threshold and second onset date](docs/images/m13/threshold-sensitivity.png)

*Within the best local search, the second onset moved from day 24.72 to day 21.26 and AICc fell by 1.33. The 15 evaluations precede the independent verification. The dashed line is a visual guide. This profile does not define an onset confidence interval.*

![Equal-weight U.S. forecasts for the next 30 days with two, three or four ranked members](docs/images/m13/ensembles.png)

*The red line is the predictive median. The gray band covers the central 95% of predictive draws. Black circles mark calibration observations and red circles mark later observations. Compare the [individual forecasts](docs/images/m13/ranked_forecasts.png) and the separate [four-day ensemble scores](docs/images/m13/ensemble_scores_4day.csv).*

For these four held-out days, each of the 12 ensembles covered one of four observations with its 95% prediction interval. Relative WIS ranged from 4.48 to 4.99, so the seven-day mean baseline performed better at this origin. Use several origins to assess forecast performance across dates.

### Rebuild the current figures

From the `python` folder, run the following command to fit the U.S. example and generate a separate set of figures. Omit `--parallel` for a serial run. The script reuses a complete fit if its settings, revision and calibration snapshot match.

```bash
python -m subepipredict.make_readme_figures --parallel
```

The default destination is `output-reference/images/`. Use `--output` to change the fit and report directory or `--images` to choose where the figures go. The figure folder includes the six plot types above, a local threshold sensitivity panel, a four-day comparison in PNG and PDF when all rules can be scored, `README_figures_info.json` and `ensemble_scores_4day.csv`. Check the independent optimization flag (`verificationStable`) before interpreting the fit.

The CSV compares equal, Akaike, inverse calibration WIS and softmax calibration WIS weights over May 12–15, 2020, with two, three and four members. Each call uses the same saved ranks and forecast seed. Weights use only calibration information. The table marks WIS rules as skipped if any calibration WIS is missing, nonfinite or nonpositive. The 30-day plots keep equal weights. A single forecast origin illustrates the workflow and cannot establish the best weighting rule across outbreaks.

To reproduce the [forecast comparison](docs/images/m13/forecast_comparison.png) and the [six additional optimization checks](docs/validation/winner_checks_m13.csv) from the completed quick-start fit, run the commands below. Omit `--parallel` if you fitted serially.

```bash
python -m subepipredict.plot_example_scores
python docs/validation/check_example_winner.py --parallel
```

The first script uses the matched forecast archives to draw a PNG and PDF. The second writes `output-reference/winner_checks.csv` and keeps the original run intact. Choose a fresh `--csv` path to repeat it. The checks use seeds 2, 5 and 11 with 60 and 180 starts at the selected threshold. Five of six agreed within tolerance. Seed 5 at 180 starts reached the higher AICc. Each budget draws a new Latin hypercube, so the two searches use different starting points.

### Your own data

Pass the same `input_dir` to the fit, forecast and reporting functions. Python looks only in that folder for both the fitting snapshot and later observations. If you omit `input_dir`, Python uses `./input` when it exists and the bundled examples otherwise. To select the examples explicitly, pass `input_dir=sp.example_input_dir()` from a checkout that includes the example datasets.

For example, place 24 weekly counts starting October 1, 2023 in `./input/weekly-flu-cases-Chile-03-15-2024.txt`. With only that file, issue a four-week forecast without scores.

```python
import subepipredict as sp

opts = sp.options().replace(cumulative1=0, outbreakx=1, caddate1='03-15-2024', cadregion='Chile',
                            caddisease='flu', datatype='cases', DT=7,
                            datevecfirst1=[2023, 10, 1], datevecend1=[2024, 6, 30])
run = dict(options=opts, input_dir="./input", output_dir="./output-chile")
sp.Run_Fit_subepidemicFramework(**run)
forecast = sp.options_forecast().replace(forecastingperiod=4, getperformance=0)
sp.plotForecast_subepidemicFramework(options_forecast=forecast, **run)
```

For retrospective scoring, put the full series through June 30 in `weekly-flu-cases-Chile-06-30-2024.txt` in the same folder. Rerun the forecast with `options_forecast=forecast.replace(getperformance=1)`. When a required verification snapshot is missing, the error names the expected file. Rolling evaluation always requires the latest snapshot. If a bundled rolling example needs to create an earlier snapshot, it uses a private copy. The result's `inputDir` records the working folder.

For prior custom forecasts, compare the observed target values in the ranked CSV with the intended data before using their scores. New forecast manifests record the data source (local or bundled), the fitting filename and the verification filename used for scoring. Ranked and ensemble prediction intervals retain their calculated values. The vertical axis includes finite observations outside the intervals, even after gaps in reporting.

## MATLAB to Python

| MATLAB | Python |
|---|---|
| `Run_Fit_subepidemicFramework(52, '05-11-2020')` | `sp.Run_Fit_subepidemicFramework(52, '05-11-2020')` |
| `[ranked, ens, base, byH] = plotForecast_subepidemicFramework(52, '05-11-2020', 4, -1)` | `ranked, ens, base, byH = sp.plotForecast_subepidemicFramework(52, '05-11-2020', 4, -1)` |
| an empty argument `[]` | `None` |
| `runSubEpiExample('mpx')` | `sp.example_settings(sp.options_mpx)` followed by the [fit and forecast calls](#choose-a-bundled-example) |
| edit `options.m` | `options=sp.options().replace(B=100, npatches_fixed=3)` |
| edit `options_forecast.m`, `options_Rt.m` | `options_forecast=sp.options_forecast().replace(...)`, `options_Rt=sp.options_Rt().replace(...)` |
| edit `options_fit_settings.m` | `fit_settings={'KUB': 5e6, 'useParallel': True}` |
| global `method1`, `dist1`, `npatches_fixed`, ... | fields of the options object; keyword arguments of the lower-level functions |
| `rng(1)` | `sp.rng(1)` (the drivers set the seed themselves: setting `rngSeed`, default 1) |
| script `plotReproductionNumber` | function `sp.plotReproductionNumber(area, date)` |
| script `plot_nsubepidemic_profiles` | function `sp.plot_nsubepidemic_profiles()` |
| `subepidemicRollingForecast(dates, 4, 52, -1, 'quiet', true)` | the same call, or `quiet=True` |
| error identifier `ME.identifier` | `exception.identifier` of `sp.SubEpiPredictError` |
| `warning('off', id)` | the `warnings` module with `sp.SubEpiPredictWarning` |

All MATLAB functions that are called by the drivers are available under their MATLAB names (`simulateSubepidemic`, `fitSubepidemicModel`, `subepidemicObjective`, `AddPoissonError`, `getAICc`, `computeWIS`, `subepidemicBaselineForecast`, `subepidemicIdentifiability`, `get_Rt`, ...). Outputs are returned as a tuple in the MATLAB order. Arguments that count things from 1 in MATLAB (the area column, ranks, the rows `epidemic_period`) count from 1 in Python too; arrays that hold indices (`fitInfo.freeIndex`, `pii.column`) are zero-based, as Python indexes arrays.

The `legacy` folder and `xticklabel_rotate.m` are not ported: nothing calls the first, and Matplotlib rotates tick labels itself.

## Options and settings

Annual ranked and ensemble forecast CSVs use the calendar year as their target key. Both forecast-only and scored trajectory filenames include the horizon. Annual quantile CSVs include the calendar year after the quantile columns.

### Choose a bundled example

`sp.example_settings` pairs a dataset with its forecast and fit settings. Pass the preset function without parentheses. The example enables seeded adaptive multistart and winner verification. It also requests local onset refinement and sensitivity plots for asynchronous models. The ordinary driver defaults are unchanged.

```python
import subepipredict as sp

opts, forecast, settings = sp.example_settings(sp.options_mpx)
run = dict(options=opts, fit_settings=settings, output_dir="output-mpx")
fit = sp.Run_Fit_subepidemicFramework(**run)[0]
sp.plotFit_subepidemicFramework(**run)
ranked, ensembles, baseline, by_horizon = sp.plotForecast_subepidemicFramework(
    options_forecast=forecast, **run)
```

| Preset | Observations used for fitting | Forecast |
|---|---:|---|
| Default U.S. deaths | 75 available, 90 requested | 4 days, equal weights |
| `options_covid` | 75 available, 90 requested | 30 days, Akaike weights and rank-specific Pearson dispersion for least squares |
| `options_tutorial` | 75 available, 90 requested | 4 days, equal weights, least squares with normal noise |
| `options_mpx` | 28 weeks | 4 weeks, inverse calibration WIS |
| `options_covid_wastewater` | 49 weeks | 4 weeks, softmax calibration WIS |
| `options_yearly` | 28 relabeled mpox observations | 4 annual steps, equal weights, demonstration dates |
| `options_measles_SC` | 21 weeks | 4 weeks, unscored, simultaneous onsets |

**Use the mpox examples to check the software.** In both the weekly series and the relabeled annual series, all 30 post-origin increments equal 10. Their scores illustrate calendar alignment and scoring mechanics. For a historical forecast evaluation, use the [U.S. daily example](#quick-start) or the [Singapore SARS holdout](#score-a-singapore-sars-holdout).

The longer mpox, annual demonstration and COVID-19 wastewater windows let the two-component asynchronous generalized logistic model qualify for finite AICc. With 10 observations and a fixed initial value, the effective sample size is 9. That leaves a zero denominator in the small-sample correction for 8 fitted parameters. The synchronous measles example uses all available weeks and skips onset refinement.

Other datasets have no later observations in the supplied archive. Their paired forecast settings disable scoring and request four steps with equal weights, except for Uganda Ebola, which requests 30 daily steps and two ranks. See the [full example list](../ensemble%20n-subepidemic%20code%20v1.0/examples/README.md). An ensemble requires at least two retained models.

### Score a Singapore SARS holdout

`sp.options_SARSsingapore2003()` covers the full 70 days through May 5, 2003. For the historical forecast, use the earlier 56-day snapshot and reserve April 22 through May 5 for scoring.

```python
import subepipredict as sp

sars, forecast, settings = sp.example_settings(sp.options_SARSsingapore2003)
run = dict(options=sars.replace(caddate1="04-21-2003"), fit_settings=settings,
           output_dir="output-sars")
sp.Run_Fit_subepidemicFramework(**run)
ranked, ensembles, baseline, by_horizon = sp.plotForecast_subepidemicFramework(
    options_forecast=forecast.replace(getperformance=1, forecastingperiod=14), **run)
assert abs(baseline[0] - 2.0714285714285716) < 1e-8
```

`sp.options()` returns the quick-start settings of `options.m` as an object; `sp.options_covid`, `options_tutorial`, `options_SARSsingapore2003`, `options_ebolaCongo1995`, `options_ebolaUganda2022`, `options_videoYoutube_Faded`, `options_videoYoutube_Uptown_Funk`, `options_mpx`, `options_measles_SC`, `options_acutelunginjury`, `options_covid_wastewater`, `options_wastewater`, `options_copd`, `options_diabetes` and `options_yearly` are the files of `examples/`, and `options_forecast_covid`, `options_forecast_ebola_uganda2022`, `options_forecast_wastewater` their forecast settings. The rules of `options.m` are applied whenever an object is made or changed: `dist1` follows `method1` for methods 1, 3, 4 and 5; `topmodelsx` is 1 with one sub-epidemic and at most `npatches_fixed` with `onset_fixed = 1`.

`fit_settings` takes the settings of `options_fit_settings.m` as a dict (bounds, log scales, optimizer options, random seed, parallel use, report limits; `help(sp.subepidemicFitSettings)` lists them). Unknown names are an error.

**Growth and capacity bounds.** For flags 0–2, the default lower bound for `r` is 0.0001. Logistic and Gompertz use `rRateBounds`, by default `(1e-3, 10)` per step. Richards uses only the lower end of this interval. For flags 1–5 each `K` must exceed its component’s initial state. The default upper limit scales with the calibration counts. See the [formulas and overrides](../README.md#model-settings).

Use `fit_settings={"legacyBounds": True}` to compare with the nominal m7 bounds. The feasibility checks for `K`, trajectory checks and zero-mean likelihoods remain active. Setting `rBoundsByKernel=False` disables the special rate limits for flags 3–5.

**Parallel runs.** `fit_settings={'useParallel': True}` runs the local solves of each multi-start on a pool of worker processes. The numbers are the same as in a serial run. It is off by default (the MATLAB file switches it on) because on Windows and macOS a script that starts worker processes must protect its entry point:

```python
import subepipredict as sp

if __name__ == '__main__':
    sp.Run_Fit_subepidemicFramework(52, '05-11-2020', fit_settings={'useParallel': True})
```

## Reusing fits

Keep the calibration data available in the input folder. Preserve the `ABC-ensem-*.mat` screen, ranked MAT files and matching `complete-ensem-*.mat` record in the same output folder. The `m11` safeguards also apply to fits made under `m13`.

- The fit driver assigns a run ID and fingerprints the calibration observations and calendar. It publishes the completion record only after checking the screen and all saved ranks.
- Forecast, fit, ranking and Rt reports verify the calibration snapshot and all saved ranks before use. Set `input_dir` to the original snapshot folder for each reader. An incomplete run requires a fresh fit. Annual origins follow the original month and day, with February 28 used for February 29 in common years.
- Rolling evaluation refits a changed calibration window, incompatible fit settings, or an incomplete or mixed set of files. Revised observations used only for evaluation lead to rescoring with the existing fit. Use `refit=True` to force refitting.
- A skipped refit produces no score rows for that origin. Inspect `R.notes` for the reason. In the quick start, `runs.statuses` records the area, success flag, reason and run ID for every requested area.

With a fixed seed, the search, bootstrap observations, refit starts and forecast noise use separate streams. Random perturbations affect only free parameters. Bootstrap refits use the calibration smoothing rule while preserving raw simulated observations and the initial condition. Count likelihoods use raw observations by default.

With `method1=0` and `dist1=2`, each rank has its own Pearson dispersion estimate. To reproduce the older rolling estimate, refit with `fit_settings={"dispersionMethod": "legacy"}`. Ranked and ensemble point scores use the nonnegative issued predictive median. Trajectory files also report `model_median` and `predictive_mean`.

## Outputs

Every driver fit has a run ID. The returned `runs[i].archiveDir` contains the complete archived fit. Each report has its own sibling directory, including multiple forecasts from one fit. The flat output filenames remain available for existing scripts. To locate completed forecasts for one fit, read the manifests.

```python
from pathlib import Path
import json

root = Path(runs[0].archiveDir).parent
for file in sorted(root.glob("forecast-*/manifest.json")):
    report = json.loads(file.read_text())
    print(file.parent, report["calibrationperiod1"], report["horizon"], report["scored"])
```

For a rolling evaluation, `R.archiveDir` holds the summary, scores and any logs. `R.forecastDirs` identifies the individual forecast archives. See the [output guide](../README.md#output-files) for storage, restoration and separate fit and predictive calibration tables.

`sp.subepidemicParameterMask(npatches, flag1, method1)` returns the applicable coordinates and placeholders. Inactive bounds do not change the search, and inactive parameters have no uncertainty estimates. The fitter preserves component labels when effective constraints differ.

The files have the names and columns the main README lists (`complete-ensem-*.mat`, `ABC-ensem-*.mat`, `modifiedLogisticPatch-ensem-*-rank-k.mat`, `ranked(k)-*.csv`, `Ensemble(k)-*.csv`, `quantile-*`, `param-*`, `PII-*`, `performance-*`, `Rt-*`, `doublingTimes-*`, `rolling-forecast-*`). CSV numbers have 15 significant digits. The MAT files are in MATLAB's version 5 format and hold the variables the plotting and forecast functions read (`RMSES`, `PS`, `Phatss`, `curves`, `data1`, `P0`, `AICc_best`, `bootstrapDiagnostics`, ...), not the whole workspace MATLAB saves. `sp.load_mat(path)` reads one; a fit made in one language has not been tested with the plotting functions of the other.

`Run_Fit_subepidemicFramework` returns one entry per successfully fitted area, including the ranking, parameter vectors, bootstrap results and filenames. The plotting functions return additional values. `plotFit_subepidemicFramework` returns the calibration scores, `plotRankings_subepidemicFramework` returns the AICc table and `plotReproductionNumber` returns the final Rt of each ranked model.

## Differences from MATLAB

- **Random numbers.** Python uses NumPy MT19937 streams derived from the seed, stage, model rank and replicate. MATLAB uses Twister for the initial search and separate MRG32k3a substreams for the bootstrap, refit starts and forecast noise. Repeat a run in the same language and environment to reproduce its draws. Use `rngSeed=None` in Python or `U.rngSeed=[]` in MATLAB to manage the random state yourself.
- **Optimizer.** MATLAB runs `fmincon` (`sqp`) from each start point; the port runs SciPy's SLSQP, in the same unit coordinates, on the same scaled objective, with the same finite-difference step and from start points drawn the same way. The likelihood surface of a two-sub-epidemic model has several local minima, and the two programs can end in different ones from the same start. The [comparison procedure](#reference-fit-and-matlab-comparison) reports differences in rankings and parameter estimates.
- **ODE solver.** MATLAB integrates all sub-epidemics with `ode15s` and stops at each threshold crossing. The sub-epidemics are coupled only through the time of that crossing, so the port integrates them one at a time with LSODA (`scipy.integrate.odeint`) at the same tolerances (1e-8 relative, 1e-10 absolute) and locates the crossing to that tolerance. Trajectories agree with an event-driven solve of the coupled system to about 1e-7 relative.
- **Negative zeros.** Interval limits below zero are set to 0, as in MATLAB, and written as `0` (never `-0`).
- **`plotReproductionNumber` with `method1 = 6`.** The MATLAB script takes the noise scale from the column of `alpha`, which is 0 for least absolute deviations, so its forecast curves carry no noise. The port uses the Laplace scale saved with the fit, as the forecast function does.
- **Messages.** Texts that say `options.m` or `options_fit_settings.m` in MATLAB say "the options" or "the fit settings". The screen prints one line per fitted candidate.
- **Data files.** A file that is not a numeric matrix (a header line, a column of dates written as text) stops with `SubEpiPredict:DataFileNotNumeric`. Every bundled file is a numeric matrix.

## Tests and validation

From the repository root, install the test dependencies and run the focused groups. The [regression workflow](../.github/workflows/regression.yml) also runs the full Python suite.

```bash
cd python
python3 -m pip install -e '.[test]'

# m11 reproducibility safeguards and seeded starts
python3 -m pytest -q tests/test_rolling_safeguards.py tests/test_seeded_starts.py

# m12 search, verification, settings and version consistency
python3 -m pytest -q tests/test_adaptive_threshold.py tests/test_settings_options.py tests/test_version.py

# m13 archives, readers, annual dates and constraints
python3 -m pytest -q tests/test_run_exports.py tests/test_fit_readers.py tests/test_annual_origins.py tests/test_parameter_constraints.py

# Full suite, including all groups
python3 -m pytest -q
```

For a shorter run, use `python3 -m pytest -q -m "not slow"`. The short run omits the rolling safeguard tests and some optimizer checks.

The Python tests check each function against an independent calculation (closed-form growth curves, the negative binomial of `scipy.stats`, hand-computed AICc, WIS and rolling summaries, the moments of every error structure), the simulation against an event-driven solve of the coupled system, the error identifiers, and whole runs with small settings: fit, plots, forecasts with every weight code, ensembles, Rt, every estimation method and growth model, synchronous onsets, weekly and yearly data, several areas, repeatability with a seed, parallel against serial, and the rolling forecast with reuse of saved fits.

Since revision `m5`, the toolbox has used rows 2 through *n* for negative-binomial fits and bootstrap refits, counting free parameters when screening and ranking models. The regression tests in `tests/test_conditional_ranking.py` check dispersion against SciPy and compare the fitted AICc of logistic and fixed-*p* generalized logistic models. The corresponding MATLAB/Octave test is `testConditionalRanking.m`.

### One-subepidemic validation

In the archived comparison, the Python fit and forecast functions in SubEpiPredict `m11` and SpatialWavePredict `SW-20` produced identical results for all nine shared estimation and noise combinations. The check used one generalized logistic component, 56 daily Singapore SARS observations through April 21, 2003, and seed `1307`. With three bootstrap refits per combination, all **27 paired refits** matched. The fitted curves, shared parameters, AICc, bootstrap draws, forecast trajectories, 23 quantiles at each of 14 forecast leads and ranked forecast scores also matched exactly.

The comparison script disables `adaptiveMultiStart` and `adaptiveThreshold` for SubEpiPredict to match the search budget of the two toolboxes. Regular `m12` fits keep both options enabled by default.

Run this command from the **SubEpiPredict repository root** with [SpatialWavePredict](https://github.com/gchowell/SpatialWavePredict-Toolbox) in a sibling directory. Adjust the path if needed.

```bash
python3 check_spatial_wave.py ../SpatialWavePredict-Toolbox --bootstraps 3
```

For the empirical negative binomial case alone, use `--case 0,2`. The [MATLAB and Octave results](../README.md#one-subepidemic-validation) compare the two toolboxes separately within each environment.

### Reference fit and MATLAB comparison

The [six archived Python figures](docs/images/) use fit revision `m5` with the bundled U.S. series (column 52), through May 11, 2020. The fit used raw counts, the generalized logistic growth equation, conditional negative-binomial estimation (`method1 = dist1 = 3`), seed 1, 20 starts per standard search and 40 bootstrap refits per rank. The four-day quick start and the 30-day equal-weight figure forecast use the same fits.

| Rank | Components | Onset threshold | AICc |
|---:|---:|---:|---:|
| 1 | 2 | 1140.5536 | 892.1349 |
| 2 | 2 | 0.0000 | 893.6629 |
| 3 | 2 | 27361.7865 | 895.5789 |
| 4 | 2 | 28501.8401 | 895.6431 |

The [machine-readable Python table](docs/validation/quickstart_python_m5.csv) gives the full-precision onset threshold, AICc and parameter estimates, one row per component. The [December 5 MATLAB comparison](docs/validation/quickstart_vs_matlab.txt) records the earlier `m3` run.

**Compare current fits under `m13`**

First [run `make_readme_figures` in MATLAB](../README.md#regenerating-the-figures) with the bundled defaults, including both adaptive searches. Then run the following command in the `python` folder of the same working copy. It reuses a matching Python fit from the figure run above or fits the model if needed.

```bash
python docs/validation/quickstart_vs_matlab.py --output ./output-reference --parallel --matlab-reference "../ensemble n-subepidemic code v1.0/output/quickstart_matlab_reference.mat"
```

The comparison lists the number of components, onset threshold and AICc at each rank, then checks rank-one growth parameters and dispersion when the two implementations select the same model. The thresholds for flagging numerical differences are 0.0001 for the onset threshold, 0.001 for AICc and 0.2% relative tolerance (plus an absolute tolerance of 1e-8) for rank-one parameter estimates.

The comparison requires `--output` so that it uses a verified local fit with the current settings. For a serial run, omit `--parallel` from both commands. To save the new table, add `--save-python ./output-reference/quickstart_python_m13.csv` to the comparison command. Preserve `quickstart_python_m5.csv` for the [local sensitivity example](../docs/adaptive-threshold.md#reproduce-the-local-sensitivity-check).

### Bounds of `r` by model (fit revision `m2`)

[`docs/validation/r_bounds_by_kernel.py`](docs/validation/r_bounds_by_kernel.py) fits the logistic, Richards and Gompertz models with the earlier count-scaled bounds and the kernel-specific bounds, on 44 calibration windows of the bundled series (Poisson likelihood, 10 start points, seed 1). The results are in [`r_bounds_by_kernel.txt`](docs/validation/r_bounds_by_kernel.txt). In that historical comparison with one sub-epidemic, the kernel-specific bounds gave a lower AICc in 35 logistic and 35 Gompertz windows and the same AICc in the other 9 of each; the earlier bounds returned a carrying capacity below half of the events already observed in 26 and 28 windows, the kernel-specific ones in none. For the Richards model the AICc was lower in 18 windows, the same in 23 and higher in 3, by 5 to 24 units with forecasts that agree to 0.1%. The quick start uses the generalized logistic model, whose bounds were unaffected by this change.

## Citation and license

Chowell G, Dahal S, Bleichrodt A, Tariq A, Hyman JM, Luo R. SubEpiPredict: A tutorial-based primer and toolbox for fitting and forecasting growth trajectories using the ensemble n-sub-epidemic modeling framework. *Infectious Disease Modelling*. 2024;9(2):411–436. [doi:10.1016/j.idm.2024.02.001](https://doi.org/10.1016/j.idm.2024.02.001)

Distributed under the [GNU General Public License v3.0](../LICENSE), like the MATLAB toolbox.
