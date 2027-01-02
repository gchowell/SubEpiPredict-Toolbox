# SubEpiPredict

SubEpiPredict fits epidemic curves and produces short-term probabilistic forecasts in MATLAB and [Python](python/README.md). It models incidence as the sum of overlapping sub-epidemics. Candidate models can fit the same observed curve with different component trajectories. The toolbox ranks these models by the corrected Akaike information criterion (AICc), forecasts from each retained fit, and combines their forecasts in ensembles.

**Version 2.3.2+m13** · Fit revision `m13` · [Changelog](CHANGELOG.md) · [Regression workflow](.github/workflows/regression.yml)

The MATLAB folder keeps its historical name, `ensemble n-subepidemic code v1.0`.

[Quick start](#quick-start) · [Example settings][examples] · [Regenerate figures](#regenerating-the-figures) · [Singapore SARS forecast](#score-a-historical-singapore-sars-forecast) · [Run regression tests](#run-regression-tests) · [Search settings](#adaptive-search) · [One-subepidemic validation](#one-subepidemic-validation) · [GrowthPredict comparison](docs/single-growth-validation.md) · [Adaptive onset thresholds](docs/adaptive-threshold.md) · [Use your own data](#use-your-own-data) · [Model settings](#model-settings) · [Forecast evaluation](#forecast-evaluation) · [Rolling origins](#rolling-origin-evaluation) · [Parameter identifiability](#parameter-identifiability) · [Output files](#output-files) · [Python version](#python-version) · [Tutorial paper](https://doi.org/10.1016/j.idm.2024.02.001) · [Video tutorial](https://www.youtube.com/watch?v=lj_-2Kre1qw)

**Refit saved models when upgrading to m13.** Keep m12 files in a separate directory. The new revision preserves component constraints and excludes unused parameters. Use the [run archives](#output-files) for sensitivity comparisons.

| Revision | What changes for a user |
| --- | --- |
| m11 reproducibility safeguards | Rolling forecasts check the calibration data, the candidate screen and every saved rank before reusing a fit. A skipped refit records a reason and produces no scores. [Fit reuse](#rolling-origin-evaluation) |
| m13 output and fit integrity | Separate archives and calibration tables, verified fit readers, annual origin checks, constraint-aware ordering and model-specific parameter masks. |
| m12 optimization | Selected candidates get fresh starting points. The toolbox then refines onset thresholds and independently checks the winner. Both searches are on by default. [Settings and diagnostics](#adaptive-search) |

## Quick start

Fit daily U.S. COVID-19 deaths through May 11, 2020, then forecast May 12–15. Both the [fitting snapshot][fit-data] and the [later snapshot for scoring][eval-data] are included.

### 1. Open the code folder

Download and extract the repository or clone it from a terminal.

```bash
git clone https://github.com/gchowell/SubEpiPredict-Toolbox.git
```

In MATLAB, set **Current Folder** to the repository root and run the commands below. Keep the code folder current while running the toolbox. It reads `input/` and writes to `output/` relative to that folder.

```matlab
cd('ensemble n-subepidemic code v1.0')
if ~isfolder('output'), mkdir('output'); end
which options -all
```

The first result should be the toolbox's own `options.m`. Fitting uses Optimization Toolbox (`fmincon`), Global Optimization Toolbox (`MultiStart`), and Statistics and Machine Learning Toolbox. Parallel Computing Toolbox is optional. The shipped settings request a parallel pool and fall back to serial fitting if the pool cannot start. To select serial fitting directly, set `U.useParallel = false;` in [options_fit_settings.m][overrides]. Run `testExamplePresets()` to check all 16 configurations without starting the optimizer. See the [example settings][examples] for forecast horizons and data availability.

### 2. Fit and forecast

```matlab
areaColumn = 52;          % U.S. series in the bundled matrix
origin = '05-11-2020';    % Last day used for fitting
horizon = 4;              % Four daily observations beyond the origin
weightCode = -1;          % Equal ensemble weights

fit = Run_Fit_subepidemicFramework(areaColumn, origin);
assert(fit.success, 'Fit skipped. %s', fit.reason)
[ranked, ensembles, baseline, byHorizon, atLead, forecastDir] = ...
    plotForecast_subepidemicFramework(areaColumn, origin, horizon, weightCode, fit.runId);
```

The first run fits the models and writes a completion record. The default adaptive search takes longer than a grid-only fit. Once the [fit driver][fit-driver] finishes, you can change the horizon or weighting scheme and run the forecast again. Refit after changing the calibration data or search settings.

The forecast and rolling drivers accept numeric codes or rule names. Use `equal` (−1), `akaike` (1, with 0 as a legacy alias), `inverse_calibration_wis` (2), or `softmax_calibration_wis` (3). For selected members with calibration scores `s`, code 2 normalizes `1/s` and code 3 normalizes `exp(-s/median(s))`. Both require one finite, strictly positive calibration WIS per member. Each origin uses its own calibration window. Each `ensemble-weights*.csv` lists the member, weight code, rule, normalized weight, AICc, and calibration WIS. An unavailable calibration score is recorded as NaN for rules that use other inputs. Earlier single- and rolling-origin code-3 runs used inverse calibration WIS. Use code 2 to reproduce those weights.

[Forecast driver][forecast-driver]

### 3. Check the forecast

The ranked forecast CSV contains the calibration observations followed by the four forecasts. Its final four rows give the target dates, recorded deaths, predictive median, and 95% prediction limits.

```matlab
file = ['ranked(1)-onsetfixed-0-flag1-1-method-3-dist-3-horizon-4-' ...
        'daily-coronavirus-deaths-USA-area-52-05-11-2020.csv'];
forecast = readtable(fullfile(forecastDir, file));
targets = forecast(end-horizon+1:end, :);
disp(targets)
assert(isequal(targets.data, [1589; 1735; 1773; 1665]))
assert(abs(baseline(1) - 63.5) < 1e-8)
```

The baseline predicts **1,675.71 deaths per day**, the mean of the last seven fitting observations. Its mean absolute error (MAE) over all four targets is **63.5 deaths per day**. Both checks use the input data and are independent of the fitted parameters.

To compare the models at the same horizon, inspect their weighted interval scores (WIS). A relative WIS below 1 favors the model over the baseline.

```matlab
fourDay = byHorizon(byHorizon(:,2) == horizon, [1 3 6 7]);
disp(array2table(fourDay, 'VariableNames', ...
    {'ModelCode','MAE','WIS','RelativeWIS'}))
```

Code `0` is the baseline, `1` is the best AICc-ranked fit, and `102` is the ensemble of ranks 1 and 2. Ranking uses the calibration period. The scores above use the subsequent four days.

### What happened at this forecast origin?

![Four-day U.S. forecast, subsequent deaths, seven-day mean and twelve relative WIS comparisons](python/docs/images/m13/forecast_comparison.png)

In the [Python m13 run](python/README.md#current-us-example), the predictive median of the four-member equal-weight ensemble fell from 1,223 to 1,040.5 deaths per day. The observations stayed above that forecast on all four days. Only May 12 fell within its 95% prediction interval. The seven-day mean gave a lower WIS than every ensemble at this origin. Use [rolling origins](#rolling-origin-evaluation) to compare rules over multiple dates.

[Four-day scores](python/docs/images/m13/ensemble_scores_4day.csv) · [Figure PDF](python/docs/images/m13/forecast_comparison.pdf) · [Fit settings](python/docs/images/m13/README_figures_info.json) · [Archived MATLAB grid fit](docs/images/model_fit.png)

### How sensitive is the second onset?

![Local sensitivity of the two-component U.S. model to its activation threshold and onset time](python/docs/images/m13/threshold-sensitivity.png)

In this Python run, refining one local minimum moved the second onset from day 24.72 to day 21.26 and reduced AICc by 1.33. Day 0 is the first observation. Both panels show the same local search. The dashed line at ΔAICc = 2 is a guide. The profile does not provide a confidence interval.

**The independent check raised an optimization warning.** With the selected threshold held at 534.63, the independent search returned AICc 894.605 versus 890.806 for the retained fit. Five of [six additional checks](python/docs/validation/winner_checks_m13.csv) met the agreement criteria. Each check used a fresh set of starts at this threshold. They did not repeat the threshold selection or establish that the components are unique.

The MATLAB example saves the sensitivity PNG when a local profile exists. [Plot a historical profile without refitting](docs/adaptive-threshold.md#try-the-two-panel-figure-without-fitting) · [Fit the U.S. example](docs/adaptive-threshold.md#fit-the-us-example)

## Run another bundled example

Use the [example runner][example-runner] from the MATLAB code folder. Each full run keeps local copies of its settings and inputs. Calls with `'check'` validate the data, calibration window and targets without optimization.

```matlab
C = runSubEpiExample('covid_wastewater','check');
disp([datevec(C.dates) C.observed])
R = runSubEpiExample('covid_wastewater');
disp(R.summary)
disp(R.forecastDir)
```

| Example | What to examine |
|---|---|
| `covid` | Least squares with rank-specific Pearson dispersion, 30-day forecast and Akaike weighting |
| `covid_wastewater` | 49 weekly observations and softmax calibration WIS weights |
| `mpx` and `yearly` | Weekly or annual alignment and scoring. All supplied follow-up increments equal 10. |
| `measles_SC` | Simultaneous onsets, 21 weekly observations and an unscored forecast |
| `copd` | Annual targets beyond the final observation |

See the [complete example table][examples] for the remaining data sets, bootstrap budgets and names.

## Score a historical Singapore SARS forecast

Start in a fresh MATLAB session at the repository root. The forecast drivers close figures and reset toolbox globals. This example reads both bundled snapshots and leaves your settings files unchanged, even if you normally run with `getperformance = 0`.

```matlab
cd('ensemble n-subepidemic code v1.0')
R = runSARSForecast();
disp(R.summary)
disp(R.folder)
```

The fit uses 56 daily case counts from February 25 through April 21, 2003. The remaining 14 counts, from April 22 through May 5, are reserved for scoring. The bundled example uses negative binomial maximum likelihood, up to two generalized logistic sub-epidemics, a standard budget of 20 starts, and 300 requested bootstrap refits per retained rank. The two top-ranked forecasts receive equal weights when both are available. The run uses seed 1 and an existing parallel pool if one is open. For a fast check of the settings, target dates and held-out counts without optimization, run `runSARSForecast('check');` from the code folder.

Each run creates a new `output/SARS-*` folder containing the inputs, local settings, `scores_14day.csv`, `experiment.mat` and the driver outputs. The returned `R.fitDir` and `R.forecastDir` point to the corresponding archives. In `R.summary`, model 0 is the seven-day mean baseline, 1 and 2 are individual ranks, and 102 is their ensemble. The baseline MAE should be 2.071429 cases per day. A relative WIS below 1 indicates improvement over this baseline for this particular forecast. Use [multiple origins](#rolling-origin-evaluation) to assess performance across dates.

## Run regression tests

Start in the repository root. The [GitHub Actions workflow](.github/workflows/regression.yml) runs on pushes, pull requests and manual dispatch. The three jobs group tests by revision. In m13 each job also tests annual dates, saved-fit readers, parameter constraints and output archives. Native MATLAB exercises the full table and graphics workflow and free-parameter optimization.

| Job | m11 checks | m12 checks |
| --- | --- | --- |
| Python 3.12 | Saved fit integrity, rolling reuse, skipped refits and random streams | Candidate selection, refinement, independent verification, settings and version consistency |
| MATLAB R2024a | Rolling safeguards, random streams, lead scores and bootstrap smoothing | Adaptive search, plot export and native `MultiStart` with a free growth rate |
| GNU Octave | Random streams and rolling lead scores | Fixed-parameter adaptive search and sensitivity plots |

The workflow also runs the remaining Python and MATLAB regression tests. To run the checks on GitHub, select **Actions → SubEpiPredict regression tests → Run workflow**.

### MATLAB

Use a fresh MATLAB session. The native optimizer test needs Optimization Toolbox and Global Optimization Toolbox. Statistics and Machine Learning Toolbox is required for the rolling test.

```matlab
cd('ensemble n-subepidemic code v1.0')
passed = runSubEpiRegression();
```

The [runner][regression-runner] calls all MATLAB test functions in the code folder. In Octave it runs a portable subset. Load the Octave statistics package before calling the runner to include the conditional ranking and Poisson checks. To test only the data and preset settings, use `testExamplePresets()` and `testSARSForecastDates()`.

The adaptive tests fit a simulated series with two components. They check the saved rankings, independent verification and the second onset. The fixed-parameter test also checks that disabling both adaptive options reproduces the original grid.

### Python

Run these commands from the repository root in a Python environment with pip.

```bash
cd python
python3 -m pip install -e '.[test]'
# m11
python3 -m pytest -q tests/test_rolling_safeguards.py tests/test_seeded_starts.py
# m12
python3 -m pytest -q tests/test_adaptive_threshold.py tests/test_settings_options.py tests/test_version.py
# m13
python3 -m pytest -q tests/test_run_exports.py tests/test_fit_readers.py tests/test_annual_origins.py tests/test_parameter_constraints.py
```

Run `python3 -m pytest -q` in the same directory for the complete suite, including the tests above.

## Use your own data

1. **Prepare the series.** Place a header-free numeric text matrix in `input/`. Each row is one regularly spaced observation and each column is an area or group. Put calendar dates in the configuration. The loader reads the first column as data.
2. **Match the filename.** In [options.m][fit-options], set the data tags, `caddate1` (the last date in the fitting file, as `mm-dd-yyyy`), `datevecfirst1` (the date of row 1, as `[year month day]`), and `outbreakx` (the column to fit). The single-origin driver reads the chosen column through the **last row of the file**. To hold out later observations, end the fitting file at the intended origin.
3. **Set the time step and count type.** For daily, weekly, or annual observations, set `DT` to `1`, `7`, or `365` and use `daily`, `weekly`, or `yearly` in the filename. A horizon of 4 means four observations at that frequency. Annual origins must fall on the first observation’s month and day. For February 29, use February 28 in common years and February 29 in leap years. A later verification file may be published between anniversaries and may contain only completed observations.

| What each value measures | `cumulative1` | Filename in `input/` |
|---|---:|---|
| New events in the interval | `0` | `<frequency>-<caddisease>-<datatype>-<cadregion>-<caddate1>.txt` |
| Total events through the interval | `1` | `cumulative-<frequency>-<caddisease>-<datatype>-<cadregion>-<caddate1>.txt` |

For cumulative data, the fitter uses `[C(1); diff(C)]`. If the first total includes events that occurred before the series began, supply interval counts. Check for missing observations and negative revisions before using a count likelihood.

**Choose how the forecast will be used** in [options_forecast.m][forecast-options].

| Goal | `getperformance` | Required data and result |
|---|---:|---|
| Issue a forecast | `0` | Supply the fitting snapshot. The forecast CSV contains predictions, with `NaN` for future observations. Forecast-score arrays are empty. |
| Score a historical forecast | `1` | Also supply a later snapshot covering the full horizon, with the same first date and columns. Set `datevecend1` in `options.m` to the date in that file's name. The toolbox exports predictions and scores. |

With these settings in place, call `Run_Fit_subepidemicFramework()` and then `plotForecast_subepidemicFramework()`. A vector of columns can be passed to the fit driver to fit each series independently. Forecast one column at a time. The forecast driver reads `datevecend1` each time it runs, so you can select a later verification snapshot after fitting without fitting again. The forecast driver checks the row count against the snapshot date, accounting for rows trimmed before fitting. Weekly reporting stamps can fall between the final observation and the next weekly target. If the verification snapshot contains no future targets, the driver issues predictions with missing observations and empty forecast scores. If it covers only part of the requested horizon, shorten the horizon for scoring or use `getperformance = 0` to issue the full horizon.

**Singapore SARS example.** Use `runSubEpiExample('SARSsingapore2003')` for an unscored forecast after the full 70-day series. Use `runSARSForecast()` to score a historical forecast from April 21.

**Annual data.** Run `runSubEpiExample('copd')` to fit the 21 annual Chatham COPD death counts and issue forecasts for 2021–2024. [COPD settings][copd-options] · [Annual data][copd-data]

**Calibration window.** The fitter uses up to the last `calibrationperiod1` rows, starting at the first positive count in that window. The default example requests 90 observations and uses all 75 available. A multi-component search needs at least 10 retained observations. A candidate with `k` parameters needs more than `k + 2` retained observations for a finite AICc, because the first observation sets the initial condition and is not counted.

## Model settings

Edit the assignments in these four files. The functions read them each time you run the corresponding analysis.

| File | What to set | Bundled example |
|---|---|---|
| [options.m][fit-options] | Data, calibration window, growth and observation models, search size, bootstrap refits | Generalized logistic growth, negative-binomial likelihood (`method1 = 3`, `dist1 = 3`), `numstartpoints = 20`, `B = 40` |
| [options_forecast.m][forecast-options] | Horizon, evaluation, ensemble weighting, retention of forecast MAT files | Four steps, `getperformance = 1`, equal weights, `deletetempfiles = 1` |
| [options_fit_settings.m][overrides] | Parallel fitting, seed, bounds, optimization and diagnostic thresholds | Seed 1, parallel starts, adaptive searches and sensitivity PNG export. [All fit settings][fit-settings] |
| [options_Rt.m][rt-options] | Generation-interval distribution and history required to estimate the effective reproduction number | Gamma distribution, `minGIcoverage = 0.99` |

A **component** is one sub-epidemic within a fitted curve. An **ensemble member** is a complete fitted model. In the example, `npatches_fixed = 2` permits one or two components. Different onset thresholds can produce several two-component candidates, so `topmodelsx = 4` can retain four distinct models. `Ensemble(4)` pools the forecasts of the first four ranks when all four are available.

With `onset_fixed = 0`, a later component starts when its predecessor reaches a candidate cumulative count. With `onset_fixed = 1`, all components start together. The fitter ranks admissible configurations by increasing AICc. For rank *k*, the evidence ratio `exp((AICc_k − AICc_1)/2)` expresses relative support for rank 1 versus rank *k*. At the default warning threshold of 100, an equal-weight ensemble still gives that model the same weight as rank 1. The [rankings plotter][rank-driver] exports AICc and relative likelihood for each retained model. Attributing a fitted component to a location or transmission event requires independent evidence.

<details>
<summary>Growth equations, estimation methods, and optimization settings</summary>

`flag1` selects the growth equation for every component. Here `C` is its cumulative count, `r` its growth rate, `p` its growth-scaling exponent, `K` its carrying capacity, and `a` its shape parameter. [Growth equations][kernel]

| `flag1` | Model | Active component's `dC/dt` |
|---:|---|---|
| 0 | Generalized growth | `r C^p` |
| 1 | Generalized logistic | `r C^p (1 − C/K)` |
| 2 | Generalized Richards | `r C^p (1 − (C/K)^a)` |
| 3 | Logistic | `r C (1 − C/K)` |
| 4 | Richards | `r C (1 − (C/K)^a)` |
| 5 | Gompertz | `r C log(K/C)` |

**Component labels and parameter bounds.** Sorting by rate requires the same initial state, activation rule and effective lower and upper bounds throughout the interchangeable group. Otherwise the components retain their assigned labels. Both ports use `subepidemicParameterMask` to determine which parameters enter a model and which remain fixed by the user. Overrides for absent parameters are ignored. For example, the generalized growth model has no carrying capacity. Its K columns are NaN in parameter CSVs and it has no K row in the identifiability table. The stored vectors retain finite placeholders for the simulator. The mask in `bootstrapDiagnostics.parameterMask` distinguishes these entries from applicable parameters, including user-fixed ones.

**Search interval for `r`.** When the growth exponent `p` varies, the units of `r` are cases^(1 − p) per time step. When `p = 1`, the units are inverse time steps. One time step corresponds to one observation. The default bounds depend on the selected growth equation. [Search space][search-space]

| `flag1` | Default interval for `r` |
|---:|---|
| 0, 1, 2 | `0.0001` to the larger of `50 × max(abs(y(1:2)))` and `10 × max(1, max(abs(y)))`, where `y` is the calibration series |
| 3, 5 | `rRateBounds`, by default `[1e-3 10]` per time step |
| 4 | The lower end of `rRateBounds` to the count-scaled upper end |

To change the per-step rate interval, set `U.rRateBounds = [lower upper]` in [options_fit_settings.m][overrides]. Use `U.rLB` and `U.rUB` to override either end. Setting `U.rBoundsByKernel = false` disables the special rate limits for flags 3–5. For Richards, interpret `r` and `a` together because they can compensate for each other when `a` is near zero. [Historical comparison][r-bounds-validation]

**Carrying capacity.** For flags 1–5 the default lower bound for each component is `IC + 1e-6 × max(1, IC)`, where `IC` is that component’s initial state. The default upper bound is `min(1e9, 1000 × max(1, sum(abs(y))))`. Check the fraction of bootstrap estimates at the bounds before interpreting a capacity estimate.

**Sensitivity to the previous bounds.** Set `U.legacyBounds = true` to use the nominal m7 limits for `r` and `K`. The minimum feasible capacity, trajectory checks and exact zero-mean likelihoods still apply. This option cannot reproduce every historical fit. Refit after changing the setting.

Since fit revision `m5`, the toolbox conditions all three negative-binomial models on the first observed count. It sets the initial condition for the trajectory. Observations 2 through *n* determine the fit, every bootstrap refit, and AICc. The sample size for AICc is *n* − 1. The parameter penalty counts the free coordinates of each fitted model, including dispersion when estimated, a searched onset threshold for multiple asynchronous components, and the profiled Gaussian variance or Laplace scale where applicable. Equal lower and upper bounds fix a parameter. A generalized logistic model with `pLB = pUB = 1` therefore has the same AICc as a logistic model with matching bounds on *r* and *K*. Refit previously saved models before using their rankings or forecasts with this revision.

`method1` selects the fitting objective. `dist1` selects the noise model used to generate bootstrap observations and future observations. Here `μ` is the fitted mean, `α` is dispersion, and `d` is a fitted variance exponent.

| `method1` | Objective | `dist1` and sampling model |
|---:|---|---|
| 0 | Unweighted least squares | `0` normal, `1` Poisson, or `2` negative binomial with variance `factor1 × μ` |
| 1 | Poisson likelihood | `1` Poisson |
| 3 | Negative-binomial likelihood | `3`, variance `μ + αμ` |
| 4 | Negative-binomial likelihood | `4`, variance `μ + αμ²` |
| 5 | Negative-binomial likelihood | `5`, variance `μ + αμ^d` |
| 6 | Least absolute deviations | `6` Laplace or `1` Poisson |

Select both `method1` and `dist1` explicitly for least squares (0) or least absolute deviations (6). For methods 1, 3, 4, and 5, `options.m` selects the matching `dist1`. These likelihoods use raw counts by default. The example's seven-point moving average helps define the candidate onset thresholds. For methods 0 and 6, `smoothfactor1` also controls the moving average used in the objective. Set the span to 1 to fit the original observations. [Fitting-series selection][fit-series]

Each bootstrap refit applies that same rule once to its synthetic observations. The stored draws stay raw and the initial condition stays fixed. The rule follows the fitting method even if you choose a different noise distribution for simulation. Forecast draws remain unsmoothed.

### Adaptive search

The first pass fits the original threshold grid. The bundled example uses `numstartpoints = 20`. By default the search reuses the previous threshold’s accepted fit as one extra starting point. Without a previous fit, it draws three times the usual number of random starts. The bootstrap has its own setting, `bootstrapStarts`.

| Fit setting | Default | Effect |
| --- | --- | --- |
| `adaptiveMultiStart` | `true` | Repeat selected grid fits and independently check the final winner. |
| `enhancedStarts` | `60` | Draw this many new Latin hypercube points per additional search, plus the standard initial guess. |
| `adaptiveThreshold` | `true` | Refine up to three local minima per asynchronous component count above one, with up to ten rounds per minimum. |
| `plotThresholdSensitivity` | `true` in the MATLAB examples | Save a plot of the best local profile when available. The underlying library setting defaults to `false`. |

The additional searches include threshold zero, the first retained threshold with delayed onset for each component count, each local AICc minimum and all candidates within 6 AICc units of the initial winner. Only a fully active fit with a lower AICc replaces an incumbent. Refinement then explores nearby thresholds. The last search uses fresh starts at the winning threshold.

**Check the result.** In the `ABC-ensem-*.mat` file, `coarseRMSES` gives the original grid ranking and `RMSES` gives the final ranking. The last row of `multiStartDiagnostics` records independent verification when enabled. Its `stable` flag is 1 if a valid repeat agrees within 0.1 AICc units and half an observation interval for the last onset. A 0 raises `SubEpiPredict:UnstableOptimization`. The best valid fit is retained. Review competing fits and repeat with additional starts before interpreting an unstable onset. A stable result alone cannot establish that the data uniquely identify a sub-epidemic.

To compare with the m11 grid search, set both switches to false in [options_fit_settings.m][overrides] and rerun the fit.

```matlab
U.adaptiveMultiStart = false;
U.adaptiveThreshold = false;
```

For Python, pass `fit_settings={"adaptiveMultiStart": False, "adaptiveThreshold": False}` to the fit driver. Keep the seed and calibration data fixed. [Adaptive search guide](docs/adaptive-threshold.md) · [Annotated MATLAB settings][settings-example]

### Simulate a curve

To plot a three-component generalized logistic curve with a specified onset threshold, run the example below from the code folder. The arguments are `flag1`, `r`, `p`, `a`, `K`, the number of components, the onset threshold, the initial count, the duration, and `onset_fixed`. Pass `[]` for a parameter the chosen model does not have. [Simulation function][simulator]

```matlab
plot_nsubepidemic(1, [0.18 0.18 0.18], [0.98 0.98 0.98], [], ...
    [10000 5000 1000], 3, 100, 1, 220, 0);
```

</details>

## Forecast evaluation

The trajectory CSV records the value used for MAE, MSE and RMSE in `point_forecast`. For ranked models and ensembles it equals `predictive_median`, the issued 0.50 quantile after observation noise, floored at zero. Ensembles use the weighted quantile of the pooled predictive draws. The flag `point_score_uses_model_median` is 0. The file retains `model_median` before observation noise and appends `predictive_mean`, the mean of the nonnegative predictive draws with ensemble weights where applicable.

To reproduce MAE or MSE through lead *h*, average absolute or squared differences between `data` and `point_forecast` over forecast rows 1 through *h*. A missing observation makes cumulative coverage unavailable for any horizon that includes it. Later observed leads still have individual scores.

For least squares with empirical negative binomial noise (`method1=0`, `dist1=2`), the default `dispersionMethod='pearson'` compares raw incidence with each accepted fit on the observation scale. It excludes the fixed initial count and fitted means below 0.5, and divides the Pearson sum by the number of usable observations minus the free curve parameter count. An undefined estimate or one at most 1 selects Poisson noise. The rank file stores the estimate and effective factor in `bootstrapDiagnostics.dispersion`. To reproduce the previous seven-observation calculation, set `U.dispersionMethod = 'legacy'` in `options_fit_settings.m` and refit. Forecasts reuse the saved factor.

For cross-toolbox MAE and MSE, use the [issued-median benchmark](docs/point-benchmark/README.md). It scores all supplied forecast files on the same held-out observations and reports the number of shared targets.

In the single-origin score table, `WIS_at_lead` scores the target at lead *h*. `WIS_through_lead` averages target scores from lead 1 through *h* for the same model and origin. Both use the 23 issued quantiles, including the median, after negative quantiles are set to zero. The table also reports absolute and squared error and 95% interval coverage for each target alongside their running means. Coverage is expressed as a percentage in the explicitly labeled columns.

Run the median regression with `testPointForecastMedians` in the MATLAB code directory. Run the WIS regression with `testIssuedWIS` in the MATLAB code directory or `python -m pytest tests/test_issued_wis.py` in the Python directory.

Each usable bootstrap parameter vector generates a model trajectory and 20 simulated observation series. The forecast CSV reports the median and central 95% interval of the simulated observations. WIS and interval coverage use the predictive distribution. [Scoring functions][performance]

| Return from `plotForecast_subepidemicFramework` | Columns in order |
|---|---|
| `ranked` | Rank, MAE, MSE, 95% coverage (%), WIS, AICc, relative likelihood |
| `ensembles` | Ensemble size, MAE, MSE, 95% coverage (%), WIS |
| `baseline` | MAE, MSE, 95% coverage (%), WIS over the full horizon |
| `byHorizon` | Model code, horizon, MAE, MSE, 95% coverage (%), WIS, WIS relative to baseline |

A `byHorizon` row with horizon `h` scores **leads 1 through h together**. For example, the four-day baseline MAE of 63.5 averages four errors. Lower MAE, MSE, and WIS are better. Relative WIS divides the model's WIS by the baseline WIS at the same horizon. Interpret the ratio only for a finite, positive baseline WIS. Coverage is the percentage of targets inside the nominal 95% interval. With four targets, one observation changes coverage by 25 percentage points.

The by-horizon score CSV records the effective averaging window in `baseline_window`. The daily baseline repeats the last seven observations' mean. The weekly and annual baselines repeat the last observation. Historical errors of the same rule supply lead-specific intervals. If history is too short for interval scores, the toolbox still reports baseline MAE and MSE. Set `U.baselineWindow` in `options_fit_settings.m` to change the averaging window. [Baseline calculation][baseline-code]

### Ensemble weights

`Ensemble(k)` pools every trajectory of ranks 1 through *k*. Each trajectory of a member carries that member's weight divided by the member's number of trajectories, and the ensemble's medians, intervals, quantiles and scores are weighted quantiles. No trajectories are drawn at random, so an ensemble does not depend on the random seed beyond its members. [Weighted quantile][weighted-quantile]

| `weight_type1` | Weight used by the forecast driver |
|---:|---|
| `-1` | Equal weights (default) |
| `1` | Akaike weights proportional to `exp(−(AICc_k − AICc_min)/2)` |
| `2` | Inverse calibration WIS. Each calibration WIS must be finite and positive. |
| `0` | Legacy code that returns the same weights as `1` and issues a warning |
| `3` | Softmax of calibration WIS, scaled by its median. |

[Forecast driver][forecast-driver] · [Weight calculations][weights]

![Thirty-day equal-weight ensemble forecasts with two to four members in Python m13](python/docs/images/m13/ensembles.png)

*These [Python m13 forecasts](python/README.md#current-us-example) cover May 12 through June 10, 2020. The red line is the predictive median, the gray band is the 95% prediction interval, and red circles mark subsequent observations. The four-day comparison above uses a separate, shorter forecast from the same fit.*

### Rolling-origin evaluation

With the bundled U.S. settings and `getperformance = 1`, the following example evaluates three four-day forecasts. Each origin already has a fitting snapshot in `input/`. All three use the same later file for evaluation.

```matlab
origins = {'04-20-2020', '04-27-2020', '05-11-2020'};
R = subepidemicRollingForecast(origins, 4, 52, -1, 'quiet', true);
disp(table(R.dates(:), R.status(:,3), logical(R.status(:,5)), R.notes(:), ...
    'VariableNames', {'Origin','SnapshotCode','Scored','Note'}))
if ~isempty(R.summaryFile)
    disp(readtable(R.summaryFile, 'VariableNamingRule', 'preserve'))
end
```

- **Which data entered the fit?** For the selected column, snapshot code `2` means the existing file matches the later series through the origin, and `3` means it differs. Both use the existing file. Code `1` means the runner wrote a missing file by truncating the later snapshot. Such a file can include reporting revisions made after the origin. The three supplied snapshots above match the later series in column 52.
- **When does the runner refit?** The runner checks the calibration history even if the filename stays the same. A change to that history, the fit revision or a fitting setting triggers a new fit. A change confined to later verification observations only requires rescoring. To force a new fit, pass `'refit', true` in MATLAB or `refit=True` in Python.
- **What protects a saved fit?** A completion record ties the candidate screen to every ranked file from one run. Missing, corrupt or mismatched records and incomplete or mixed ranks trigger a refit during rolling evaluation. Keep these files together with the calibration snapshot. For a single-origin forecast, rerun the fit if the check fails.
- **What if a refit is skipped?** The runner records the reason in `R.notes` and emits no scores for that origin. With `'quiet', true`, inspect the per-origin log in `output/`. By default, the first replaced files are backed up in `output/replaced-by-rolling/`.
- **How should scores be compared?** `R.scoresFile` contains one row per scored origin, model and horizon. `R.summaryFile` reports mean WIS for leads 1 through *h* and for lead *h* alone. The ratio of mean WIS compares paired origins. The typical ratio is the geometric mean of positive paired ratios. A tie counts as half a win in the share of origins with better WIS. Nearby origins can share targets. [Rolling forecast][rolling] · [Summary calculations][rolling-summary]

**Missing verification outcomes.** If lead 2 is missing and lead 3 is observed, the origin still contributes to WIS and 95% coverage at lead 3. Scores through lead 3 require all three observations. This applies to missing values within the verification series. The driver still skips origins that extend beyond the end of the file.

`R.scores` and its CSV append `WIS_at_lead` and `coverage95_pct_at_lead`. The first eight columns of `R.scores` retain their order. In `R.summary`, `dates` counts origins with MAE through the given lead. Columns 14–16 give the separate counts for WIS at that lead (`dates_WIS_at_lead`), WIS paired with a baseline on the same dates (`dates_WIS_relative_at_lead`), and coverage at that lead (`dates_coverage95_at_lead`). A row can have `dates = 0` and valid scores at that lead.

The summary function still accepts legacy eight-column matrices and returns 13 columns for them. Those matrices cannot recover individual scores after a gap. Rerun rolling evaluation with unchanged data and settings to regenerate the scores using eligible saved fits.

## Parameter identifiability

For each ranked model, the toolbox refits `B` synthetic datasets with its component count and onset threshold fixed. Its 95% bootstrap intervals describe practical identifiability conditional on that configuration. Structural identifiability requires a separate analysis.

Run the fit plotter to write one CSV per rank and a combined report. This example displays the estimated parameters for the best-ranked model in the quick start.

```matlab
plotFit_subepidemicFramework(areaColumn, origin);
file = ['PII-topRanked-onsetfixed-0-flag1-1-method-3-dist-3-' ...
        'daily-coronavirus-deaths-USA-area-52-05-11-2020.csv'];
D = readtable(fullfile('output', file));
disp(D(D.ranked_model == 1 & D.fixed == 0, ...
    {'parameter','estimate','CI_LB','CI_UB','PII_ratio','fracLB','fracUB'}))
```

| Columns | How to read them |
|---|---|
| `estimate`, `median`, `CI_LB`, `CI_UB` | Observed-data estimate, bootstrap median, and 2.5th and 97.5th bootstrap percentiles |
| `PII` | Parameter identifiability index, `log10(CI_UB / CI_LB)`. A value of 1 means a tenfold interval. A nonpositive lower limit gives `NaN`. |
| `PII_ratio`, `PII_scale`, `PII_box`, `PII_rangeFrac` | Fraction of the search width covered by the interval. On the log scale (`PII_scale = 1`), use `PII / PII_box`. On the linear scale (`0`), use `PII_rangeFrac`. The default warning starts at 0.50 for free parameters. |
| `fracLB`, `fracUB`, `bound_LB`, `bound_UB` | Fraction of refits near each search bound and the bounds themselves. The tolerance is 0.1% of the absolute bound value, so a zero bound requires an exact hit. |
| `MCSE_CI_LB`, `MCSE_CI_UB`, `MCSE_PII` | Monte Carlo standard errors of the two endpoints and PII due to the finite number of refits |
| `fixed` | `1` for a parameter held fixed during fitting |

For example, `PII_ratio = 0.60` means the interval spans 60% of the allowed width on the selected scale. Even with a narrow interval, a high `fracUB` means many estimates reached the upper bound. Interchangeable components are ordered by increasing growth rate `r`, with carrying capacity `K` breaking ties. [Diagnostic definitions][pii]

The bundled `B = 40` illustrates the workflow. For reported intervals, increase `B` and check whether endpoint estimates stabilize. The ranked MAT file's `bootstrapDiagnostics` records convergence, fallback use, and the number of active components per refit. An unresolved refit can still contribute its best valid endpoint.

## Output files

**Keep the run archive when comparing settings.** Under `output/runs/<fitRunId>/`, each completed driver fit has a `fit/` directory with the screen, ranks, completion record and associated profiles. Each forecast, diagnostic, rankings or Rt report gets a fresh sibling directory. A `manifest.json` lists that invocation’s files and settings. Ignore directories without a manifest. Every refit creates a new ID, even when its options match an earlier run. Budget storage for copies of the MAT files.

The flat `output/` directory remains the working set for the drivers and holds the latest copy of each exported filename. It can include unrelated files from earlier invocations. An unscored forecast moves matching score copies to `output/runs/superseded-*/`. Keep separate working directories for simultaneous fitting jobs. Keep the original input snapshots for verification. To restore a fit, copy the contents of its `fit/` directory into an empty working output directory and restore the corresponding calibration input.

In MATLAB, `status = Run_Fit_subepidemicFramework(...)` returns `status(i).archiveDir`. Use `[~,~,~,~,~,folder] = plotForecast_subepidemicFramework(...)` to locate the exact forecast. Rolling calls return `R.archiveDir`, `R.forecastDirs` and the archived paths in `R.scoresFile` and `R.summaryFile`. The [Python interface](python/README.md#outputs) follows the same directory structure.

Use `performance-calibration-topRanked-*.csv` from the forecast directory for predictive calibration WIS and ensemble weights. The separate `performance-calibration-fit-topRanked-*.csv` contains scores for the synthetic calibration samples shown by the fit plotter. Plot order does not change these tables. In the patterns below, `k` is the rank of an individual fit or the number of models in an ensemble.

| What to find | Filename pattern | Created by |
|---|---|---|
| Adaptive profiles and optional sensitivity figure | `*-refinementProfile.csv`, `*-refinementSummary.csv`, `*-thresholdSensitivity.png` | Fit driver |
| Candidate search and saved ranked fits | `ABC-ensem-*.mat`, `modifiedLogisticPatch-ensem-*-rank-k.mat` | Fit driver |
| Completion record for a validated set of ranks | `complete-ensem-*.mat` | Fit driver |
| AICc and relative likelihood for each rank | `AICc-topRanked-*.csv` | Rankings plotter |
| Parameter summaries and identifiability | `param-*-ranked(k)-*.csv`, `PII-ranked(k)-*.csv`, `PII-topRanked-*.csv` | Fit plotter |
| Observations, predictive median, 95% limits | `ranked(k)-*.csv`, `Ensemble(k)-*.csv` | Forecast plotter |
| 23 predictive quantiles from 0.01 through 0.99 | `quantile-ranked(k)-*.csv`, `quantileTimes-Ensemble(k)-*.csv` | Forecast plotter |
| Weight, AICc and calibration WIS of each ensemble member | `ensemble-weights(k)-*.csv` | Forecast plotter |
| Calibration and forecast scores | `performance-calibration-*.csv`, `performance-forecasting-*.csv`. The `byHorizon` forecast file includes the baseline | Fit and forecast plotters |
| Propagated trajectories and simulated observations | `Forecast-modifiedLogisticPatch-*.mat` (set `deletetempfiles = 0` to keep) | Forecast plotter |
| Performance across origins | `rolling-forecast-scores-*.csv`, `rolling-forecast-summary-*.csv`, and one `rolling-log-*.txt` per origin with `'quiet', true` | Rolling forecast |
| Sequential doubling times and effective reproduction number | `doublingTimes-*.csv`, `Rt-ranked(k)-*.csv` | Fit or forecast plotter for doubling times, `plotReproductionNumber` for reproduction numbers |

The point-forecast and quantile CSVs contain calibration rows followed by forecast rows. Their last `horizon` rows are the forecasts. Daily and weekly point-forecast files include calendar dates. For annual data, ranked and ensemble trajectories use the calendar `year` as the target key. Annual quantile files also include `year` after the quantile columns. A four-year forecast following 2020 has target years 2021–2024. Forecasts can be joined directly to an annual verification CSV with columns `year,data`.

Ranked and ensemble trajectory filenames include the origin and horizon in both forecast-only and scored runs. Two- and four-step forecasts from the same origin can be kept in one output folder. To update an older CSV with a sequential year or a horizon-free filename, run the forecast driver again on the saved fit.

Doubling times are measured from the first cumulative count in the fitted window. The toolbox records the first crossing of each doubling threshold (2, 4, 8, … times the starting count), interpolating linearly between observations. An exact doubling at the last observation counts. A plateau is dated at its first observation at the threshold. A zero starting count yields no relative doubling time.

<details>
<summary>Saved arrays and the effective reproduction number</summary>

| MAT-file variable | Contents |
|---|---|
| `Phatss` | One bootstrap parameter vector per refit |
| `curves` | Synthetic observations generated around the fitted curve |
| `curvesforecasts1` | Model trajectories propagated from bootstrap parameter estimates |
| `curvesforecasts2` | Simulated observations after adding observation noise |

To estimate the effective reproduction number, choose a gamma, exponential, or fixed generation interval in [options_Rt.m][rt-options], then run `plotReproductionNumber` after fitting. The script reads saved fits and clears the workspace and open figures on entry. Express the mean in observation steps and the variance in squared steps. For weekly data, divide a mean in days by 7 and a variance in days squared by 49. Early estimates are blank until the available history covers `minGIcoverage` of the generation-interval distribution.

</details>

### Interpreting AICc exports

The top-ranked AICc table reports `neg2_log_likelihood` and `complexity_penalty`. Their sum is AICc. The penalty is 2k + 2k(k+1)/(n_eff−k−1), where k counts estimated quantities and n_eff counts informative observations. Compare fits on the same response, observation rows and initial-condition convention. The ranking CSV includes both components for each candidate saved by this revision. When re-exporting an older screen, the stored AICc total and relative likelihood remain available. Refit to populate the two component columns.

## Regenerating the figures

Start in the MATLAB code folder with the bundled settings. Use a fresh session because the drivers close open figures. The original U.S. example uses 20 standard starts, 60 enhanced starts and 40 requested bootstrap refits per rank. This is a demonstration budget. Check the stability of intervals with more refits for a substantive analysis.

```matlab
make_readme_figures('check');       % Check the two snapshots and forecast calendar
F = make_readme_figures();          % Fit once, compare weights and export
disp(F.folder)
disp(F.stable)
disp(readtable(F.comparison))
```

If the quick-start fit has already completed in the code folder, use `F = make_readme_figures(true);` to reuse it. The script checks the calibration snapshot, fit revision, settings, search budget and ranks. It stops on a mismatch. Named examples in separate folders have their own archives.

- `F.folder` contains new figures under `output/runs/<fitRunId>/figures-*/`, a settings record and a manifest. With four retained ranks and a local profile, the seven PNGs show fits, parameters, AICc rankings, component profiles, ranked forecasts, ensembles and threshold sensitivity. Review `F.stable` before interpreting fitted components. A zero records disagreement in independent verification.
- `F.comparison` compares four-day forecasts with two to four members under each of the four rules. The WIS rules use predictive calibration scores. Missing or nonpositive calibration WIS causes those rules to be skipped with a reason. The 30-day figures always use equal weights.
- `F.fitDir`, `F.diagnosticsDir`, `F.rankingsDir`, `F.checkDir` and `F.forecastDir` identify the corresponding archives. `F.reference` contains the estimates for MATLAB–Python comparison. A copy is written to `output/quickstart_matlab_reference.mat`.

For the Python figures and optional four-day comparison panel, see [rebuild the current figures](python/README.md#rebuild-the-current-figures). To draw the comparison from MATLAB output, run `python3 -m subepipredict.plot_example_scores "/absolute/path/to/F.folder"` from the Python directory with the path printed above. This panel requires 12 scored ensembles. It goes into a new sibling folder with the suffix `-comparison`.

The historical [MATLAB m5 figures](docs/images/README_figures_info.txt) and [m7 sensitivity example](docs/adaptive-threshold.md#reproduce-the-local-sensitivity-check) remain in `docs/images/`. Each new MATLAB export goes into a separate run folder. The current examples displayed above use the Python implementation.

## One-subepidemic validation

**In the archived comparison, SubEpiPredict `m11` and SpatialWavePredict `SW-20` agreed exactly on all nine shared estimation and noise combinations.** Each comparison used the same 56 daily Singapore SARS observations through April 21, 2003, with 23 predictive quantiles for each of the next 14 days. The two toolboxes used matched settings and random streams within each run.

| Environment | Model | Refits per combination | Paired refits | Largest absolute score difference |
|---|---|---:|---:|---:|
| MATLAB, native `MultiStart` | Logistic | 10 | 90 | 0 |
| MATLAB, quick | Logistic | 3 | 27 | 0 |
| Octave 7.3.0, quick | Logistic | 3 | 27 | 0 |
| Python, public fit and forecast functions | Generalized logistic | 3 | 27 | 0 |

In native MATLAB, the maximum absolute difference was also zero for parameter estimates, objective values, AICc, bootstrap samples, refitted parameters, forecast trajectories and predictive quantiles. The fixed-parameter checks covered six growth laws, both onset modes and six shared objectives. SpatialWavePredict’s Pearson objective with Poisson noise (`method1=2`, `dist1=1`) passed a separate formula check and is excluded from the nine comparisons.

Both toolboxes also passed `testPointForecastMedians` for individual and weighted ensemble forecasts. The test recomputes MAE and MSE from the issued predictive median, checks the predictive mean and verifies that a missing observation leaves cumulative coverage undefined.

These results measure agreement between the toolboxes within each environment. Estimating interval calibration or forecast accuracy across outbreaks requires separate evaluation.

### Reproduce the comparison

Use complete copies of [SubEpiPredict](https://github.com/gchowell/SubEpiPredict-Toolbox) and [SpatialWavePredict](https://github.com/gchowell/SpatialWavePredict-Toolbox) for this check. The current comparison scripts use SubEpiPredict m13 with both adaptive options disabled to match the search budget of SpatialWavePredict SW-20. The table above reports the earlier comparison. Start MATLAB in SubEpiPredict’s `ensemble n-subepidemic code v1.0` folder. At the prompt, select `simulateSpatialWave.m` in SpatialWavePredict’s `spatialWave_subepidemicFramework code` folder.

```matlab
R = check_spatial_wave('quick',3);
T = check_spatial_wave('native',10,R.spRoot,R.swRoot);
assert(strcmp(R.status,'PASS') && strcmp(T.status,'PASS'))
disp(array2table(T.summary,'VariableNames',T.columns))

cd(R.spRoot)
testPointForecastMedians
cd(R.swRoot)
testPointForecastMedians
cd(R.spRoot)
```

Quick mode uses Statistics and Machine Learning Toolbox. Native mode also requires Optimization Toolbox and Global Optimization Toolbox. For the [Python comparison](python/README.md#one-subepidemic-validation), use the same two repositories.

## Reproducibility and troubleshooting

For a reproducible run, keep the input snapshots and options files with the outputs. Record the Git commit, MATLAB and toolbox versions, seed, `B`, horizon, and weighting scheme. The ranked MAT file stores the fit revision and settings in `fitSignature`. The default seed (`1`) resets the generator at the start of each area's fit and when plotting fits, forecasting, or estimating the reproduction number. Set `U.rngSeed = [];` to manage the stream yourself. [Fit settings][overrides]

When comparing calibration windows or smoothing spans for the same area, origin and horizon, copy the ranked trajectory CSVs to a separate results folder after each run. Their filenames omit `calibrationperiod1` and `smoothfactor1`, so the next run can overwrite the earlier forecasts.

The fit and forecast plotters write separate calibration CSVs, so you can run them in either order. Use `performance-calibration-fit-topRanked-*.csv` for scores on synthetic calibration samples, AICc and relative likelihood. Use `performance-calibration-topRanked-*.csv` for predictive calibration scores, including WIS. The rankings plotter also reports AICc and relative likelihood in `AICc-topRanked-*.csv`.

| Symptom | What to check |
|---|---|
| MATLAB cannot find an input file or a saved rank | Check the current folder, snapshot date, column, and `cumulative-` prefix. Fit the same series and settings before plotting |
| The fitter skips a series or retains fewer ranks than requested | Check the retained observations and the candidate diagnostics for inactive components or insufficient data for AICc |
| An older fit warns that its parameter bounds were rebuilt | The identifiability report uses the current bounds when the saved fit lacks them. Rerun the fit with the intended bounds before interpreting bound-relative diagnostics. |
| A fit differs from an earlier revision | Refit under m13 and check the saved fit signature. For a sensitivity comparison with m7 limits, use `U.legacyBounds = true`. To also disable the kernel-specific rate limits introduced in m2, set `U.rBoundsByKernel = false`. |
| An AICc differs from a historical run | The AICc is now the complete likelihood of the calibration points after the first one, the same quantity as in GrowthPredict and QuantDiffForecast. Least squares uses the complete Gaussian log-likelihood (before: `n*log(SSE)`). The Poisson and negative-binomial values include `sum(log(y!))` (before: twice the objective without it, about -1.09e6 in the quick start). The first point is not counted, because the model starts at the first observation and every fitted curve passes through it: the sample size is `n - 1`, and its residual, which is not zero when least squares is fitted to a moving average, is left out. Least squares counts the residual variance as a parameter whatever `dist1` is (before: only for `dist1 = 0`). The fitted parameters of a candidate do not change; AICc values are not comparable with earlier ones. Within one run the constants are the same for every candidate; the smaller sample size changes AICc differences slightly, so close rankings and Akaike weights can change, and a candidate needs one more observation. The rolling forecast fits again a date saved before `m3`. Historical results from revision `m3` are archived in the [December 5 comparison](python/docs/validation/quickstart_vs_matlab.txt). Read the figure settings for the revision and objective used by the displayed plots. |
| A generalized Richards fit (`flag1 = 2`) differs from one saved before fit revision `m4` | The model is now `r C^p (1 − (C/K)^a)`, with the exponent `a` on `C/K`, as in GrowthPredict. With `p = 1` it is the Richards model (`flag1 = 4`) and with `a = 1` the generalized logistic model (`flag1 = 1`). Before, it was `r C^p (1 − C/K)^a`, a different curve for `a ≠ 1`: estimates of `a`, `r`, and `K` from the two forms are not comparable, and the earlier form is no longer available. Fits with any other `flag1` do not change. The rolling forecast fits again a date saved before `m4`. |
| `fracUB` is high for `r` in a logistic or Gompertz fit | The estimates reached the upper end of `rRateBounds`, 10 per time step by default. Widen it with `U.rRateBounds` and refit. |
| Ranks change with the seed | Increase `numstartpoints` and compare AICc differences across fits. Increase `B` when the bootstrap interval endpoints vary |
| A rolling origin was skipped or refitted | Read `R.notes` and the per-origin log (`'quiet', true`). Check snapshot dimensions, available follow-up, and fit signature |
| Forecast propagation skips refits | Inspect the warnings for the affected rank. The default stops when more than 5% of its refits cannot be propagated |

## Python version

The folder [`python`](python) holds a Python port of the toolbox (NumPy, SciPy and Matplotlib; no MATLAB needed). The functions keep their MATLAB names and argument order, and the output files keep their names and layouts:

```python
import subepipredict as sp

sp.Run_Fit_subepidemicFramework(52, '05-11-2020')
ranked, ensembles, baseline, byHorizon = sp.plotForecast_subepidemicFramework(52, '05-11-2020', 4, -1)
```

Install it from the repository root with `pip install -e python`. The [Python README](python/README.md#reference-fit-and-matlab-comparison) explains how to compare current MATLAB and Python fits. Both figure generators request a 30-day forecast with equal ensemble weights. The two implementations use different random draws for bootstrap intervals and forecast simulations.

## Citation

Chowell G, Dahal S, Bleichrodt A, Tariq A, Hyman JM, Luo R. **SubEpiPredict: A tutorial-based primer and toolbox for fitting and forecasting growth trajectories using the ensemble n-sub-epidemic modeling framework.** *Infectious Disease Modelling*. 2024;9(2):411–436. [Tutorial paper](https://doi.org/10.1016/j.idm.2024.02.001)

For the underlying ensemble framework, see Chowell et al. (2022), *An ensemble n-sub-epidemic modeling framework for short-term forecasting epidemic trajectories: Application to the COVID-19 pandemic in the USA*. [PLOS Computational Biology](https://doi.org/10.1371/journal.pcbi.1010602)

<details>
<summary>BibTeX</summary>

```bibtex
@article{Chowell2024SubEpiPredict,
  author  = {Chowell, Gerardo and Dahal, Sushma and Bleichrodt, Amanda
             and Tariq, Amna and Hyman, James M. and Luo, Ruiyan},
  title   = {{SubEpiPredict}: A tutorial-based primer and toolbox for fitting
             and forecasting growth trajectories using the ensemble
             n-sub-epidemic modeling framework},
  journal = {Infectious Disease Modelling},
  year    = {2024},
  volume  = {9},
  number  = {2},
  pages   = {411--436},
  doi     = {10.1016/j.idm.2024.02.001}
}
```

</details>

## License and contact

SubEpiPredict is distributed under the [GNU General Public License v3.0](LICENSE). For software questions or reproducible bug reports, contact Gerardo Chowell through the [GitHub issue tracker](https://github.com/gchowell/SubEpiPredict-Toolbox/issues).

[fit-data]: ensemble%20n-subepidemic%20code%20v1.0/input/cumulative-daily-coronavirus-deaths-USA-05-11-2020.txt
[eval-data]: ensemble%20n-subepidemic%20code%20v1.0/input/cumulative-daily-coronavirus-deaths-USA-05-09-2022.txt
[fit-options]: ensemble%20n-subepidemic%20code%20v1.0/options.m
[forecast-options]: ensemble%20n-subepidemic%20code%20v1.0/options_forecast.m
[overrides]: ensemble%20n-subepidemic%20code%20v1.0/options_fit_settings.m
[fit-settings]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicFitSettings.m
[settings-example]: ensemble%20n-subepidemic%20code%20v1.0/options_fit_settings_example.m
[search-space]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicSearchSpace.m
[r-bounds-validation]: python/docs/validation/r_bounds_by_kernel.txt
[fit-series]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicFitSeries.m
[rt-options]: ensemble%20n-subepidemic%20code%20v1.0/options_Rt.m
[kernel]: ensemble%20n-subepidemic%20code%20v1.0/modifiedLogisticGrowthPatch.m
[simulator]: ensemble%20n-subepidemic%20code%20v1.0/simulateSubepidemic.m
[pii]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicIdentifiability.m
[weights]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicEnsembleWeights.m
[weighted-quantile]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicWeightedQuantile.m
[forecast-driver]: ensemble%20n-subepidemic%20code%20v1.0/plotForecast_subepidemicFramework.m
[performance]: ensemble%20n-subepidemic%20code%20v1.0/computeforecastperformance.m
[rolling]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicRollingForecast.m
[rolling-summary]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicRollingSummary.m
[fit-driver]: ensemble%20n-subepidemic%20code%20v1.0/Run_Fit_subepidemicFramework.m
[rank-driver]: ensemble%20n-subepidemic%20code%20v1.0/plotRankings_subepidemicFramework.m
[baseline-code]: ensemble%20n-subepidemic%20code%20v1.0/subepidemicBaselineForecast.m
[copd-options]: ensemble%20n-subepidemic%20code%20v1.0/examples/options_copd.m
[example-runner]: ensemble%20n-subepidemic%20code%20v1.0/runSubEpiExample.m
[regression-runner]: ensemble%20n-subepidemic%20code%20v1.0/runSubEpiRegression.m
[examples]: ensemble%20n-subepidemic%20code%20v1.0/examples/README.md
[copd-data]: ensemble%20n-subepidemic%20code%20v1.0/input/yearly-copd-deaths-CHATHAM-12-31-2020.txt
