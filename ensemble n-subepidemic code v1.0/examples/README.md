# Run a SubEpiPredict example

Start in a fresh MATLAB session at the repository root. The drivers close figures and reset toolbox globals. The example runner works in its own folder so you can keep your current options files.

```matlab
cd('ensemble n-subepidemic code v1.0')
testExamplePresets()                           % Check all 16 configurations without fitting
C = runSubEpiExample('covid_wastewater','check');
disp([datevec(C.dates) C.observed])
R = runSubEpiExample('covid_wastewater');     % Run one example
disp(R.summary)
disp(R.folder)
```

Use the exact name in the first column. All presets use generalized logistic growth. The number of rows is the usable calibration length after truncation and removal of leading zeros. B is the requested number of refits **per rank**. A horizon is measured in observations at the listed frequency.

## Examples with verification data

| Name | Series | Rows | Estimation and noise | B | Horizon | Ensemble weights |
|---|---|---:|---|---:|---:|---|
| `quickstart` | Daily U.S. COVID-19 deaths | 75 | Negative binomial likelihood | 40 | 4 | Equal |
| `covid` | Same daily U.S. series | 75 | Least squares with Pearson dispersion | 40 | 30 | Akaike |
| `tutorial` | Same series, tutorial settings | 75 | Least squares with normal noise | 300 | 4 | Equal |
| `covid_wastewater` | Weekly U.S. wastewater, South, column 4 | 49 | Least squares with normal noise | 300 | 4 | Softmax calibration WIS |
| `mpx` | Weekly U.S. mpox, scoring demonstration | 28 | Least squares with normal noise | 300 | 4 | Inverse calibration WIS |
| `yearly` | Mpox relabeled as annual data, calendar demonstration | 28 | Least squares with normal noise | 300 | 4 | Equal |

For an additional historical check, `R = runSARSForecast()` fits 56 daily Singapore SARS observations through April 21, 2003 and scores the next 14. Its baseline MAE is 2.071429. The full-series preset below answers a different question by forecasting beyond May 5.

**Interpretation matters.** The supplied weekly mpox and annual demonstration files both extend the calibration series with 30 identical increments of 10. Use them to check dates, cumulative-to-incidence conversion and scoring logic. Use the historical U.S. deaths or Singapore SARS examples to illustrate forecast evaluation. The October 2024 wastewater snapshot revises earlier observations. The runner fits the December 2022 file and takes only subsequent targets from the later snapshot.

## Examples beyond the final observation

These use equal weights when two or more ranks qualify. They produce dated forecasts and predictive calibration metrics. Held-out performance is unavailable, so the baseline and forecast score arrays are empty.

| Name | Series | Rows | Estimation | B | Horizon |
|---|---|---:|---|---:|---:|
| `SARSsingapore2003` | Singapore SARS, daily | 70 | Negative binomial | 300 | 4 |
| `ebolaCongo1995` | Congo Ebola, daily, placeholder dates | 129 | Negative binomial | 300 | 4 |
| `ebolaUganda2022` | Uganda Ebola, daily | 97 | Negative binomial | 300 | 30 |
| `videoYoutube_Faded` | YouTube views, daily | 86 | Least squares | 300 | 4 |
| `videoYoutube_Uptown_Funk` | YouTube views, daily | 116 | Least squares | 300 | 4 |
| `acutelunginjury` | U.S. acute lung injury, weekly | 46 | Least squares | 300 | 4 |
| `measles_SC` | South Carolina measles, weekly, simultaneous onset | 21 | Least squares | 40 | 4 |
| `wastewater` | U.S. viral activity level, weekly | 40 | Least squares | 300 | 4 |
| `copd` | Chatham COPD deaths, annual | 21 | Least squares | 300 | 4 |
| `diabetes` | Diabetes deaths, region usmx, annual | 32 | Least squares | 300 | 4 |

The video examples search up to six components and can take substantially longer. Choose one example to fit after checking all of them.

## How the settings work

- **Data and forecast pairing.** The runner copies `options_<name>.m` into its working directory as `options.m`. It uses the matching `options_forecast_<name>.m` when present. Uganda uses the historical suffix `ebola_uganda2022`. Other presets use four steps and equal weights, with scoring enabled only when later observations exist. `quickstart` uses the active `options.m` and `options_forecast.m` in the code folder. The table assumes the shipped versions.
- **Fit settings.** The runner copies the active `options_fit_settings.m`. The supplied configuration uses seed 1, raw counts for count likelihoods, adaptive multistart, independent verification and threshold refinement for eligible delayed onsets. If a local profile is available, its PNG and CSV files accompany the fit. The synchronous measles example has no delayed onset to refine.
- **Sample size.** Two delayed generalized logistic components fitted by least squares have eight estimated quantities including the threshold and residual variance. The first observation sets the initial condition. AICc therefore needs more than ten rows. Preflight checks the actual usable rows and the parameter mask at the configured component cap. Passing this check does not guarantee that every component activates or that the data identify all parameters.
- **Uncertainty.** For `covid`, the Pearson estimate for each rank determines the negative binomial simulation noise. A missing estimate or a factor at most one selects Poisson noise. The quick start keeps its negative binomial likelihood. B = 40 is a demonstration budget. Check the stability of interval endpoints with more refits before interpreting tails.
- **Scoring.** Both WIS rules require positive finite predictive calibration scores for all selected members. Held-out outcomes enter only the evaluation. Use several [rolling origins](../../README.md#rolling-origin-evaluation) before recommending a weighting rule.

## Inspect the run

Each full run saves the selected settings, snapshots and `experiment.mat` under `output/<name>-*/`. In that folder, `output/runs/<fitRunId>/` contains the fit, fit diagnostics, rankings and forecast archives. Check each manifest and the independent verification flag in the screen MAT file. The fit diagnostic tables describe synthetic calibration samples. Ensemble weights use the separate predictive calibration tables from the forecast.

`R.fitDir` and `R.forecastDir` locate the archives. For a scored run, the columns of `R.summary` are model code, horizon, MAE, MSE, 95% coverage in percent, WIS and relative WIS. `R.byHorizon` contains cumulative scores through each horizon. `R.atLead` gives WIS and coverage at each individual lead in the same row order. In an unscored run use the trajectory CSVs in `R.forecastDir`.

To regenerate the U.S. reference panels and compare all four rules from one fit, follow the [figure workflow](../../README.md#regenerating-the-figures).
