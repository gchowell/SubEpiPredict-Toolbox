# Changelog

One version number covers the MATLAB toolbox and the Python port. It is recorded in [`CITATION.cff`](CITATION.cff), `python/pyproject.toml` and `subepipredict.__version__`, and each version has a Git tag of the same name with a leading `v` (for example `v2.1.0`; the tag of 2.0.1 is `2.0.1`, without the `v`).

The **fit revision** (`fitRevision` in `subepidemicFitSignature.m`, `FIT_REVISION` in the Python port) changes whenever the numbers of a fit can change. Every change of fit revision gets a new version, so a version identifies the numbers it produces.

## 2.3.2+m13 — 2027-01-02 (fit revision m13)

- Python now uses one input folder for fitting and verification. If a required verification file is missing, scoring stops with a message naming the file. Use `getperformance=0` to issue a forecast before observations are available.
- Python forecast manifests record the input source and snapshot filenames. Rolling examples that need to create earlier snapshots use a private copy of the bundled data.
- MATLAB and Python now include all finite observations when scaling ranked and ensemble forecast plots. Observations outside the 95% prediction interval remain visible, even after a gap in reporting.
- The documentation clarifies how to score custom data and which calibration CSVs the fit and forecast plotters produce. New regression tests cover input selection and plot limits.
- Fit revision `m13` is unchanged. If a previous Python run used a custom dataset with a bundled example filename, verify the observed targets in the ranked forecast CSV. Recompute scores with the intended verification file if the targets differ.

## 2.3.1+m13 — 2027-01-02 (fit revision m13)

- The source archive now includes the MATLAB example and regression runners, checks for the 16 example configurations, and the Python example settings.
- Both guides describe the updated example presets. The archive includes all eight m13 PNG figures, the four-day forecast comparison PDF, the score table and the supporting validation files.
- The fit revision remains `m13`. Refit any analysis whose input data or fit settings have changed.

## 2.3.0+m13 — 2027-01-01 (fit revision m13)

- Refit after upgrading. The new fit revision preserves labels for components with different constraints and excludes unused model parameters from estimation and uncertainty summaries. Custom bounds for an unused coordinate have no effect.
- Every completed driver fit has its own archive under `output/runs/<fitRunId>/fit`. Forecasts and diagnostic exports get separate subfolders with manifests. Rolling summaries are archived by invocation. The original flat filenames remain convenient copies of the most recent export of each file.
- Fit, ranking, reproduction number and forecast readers check the committed run and calibration history. Old surplus ranks cannot reappear in a new fit. Python rolling backups now include the completion record.
- Annual origins must match the observation anniversary. February 29 falls on February 28 in common years. The synthetic yearly example now uses a consistent anniversary.
- Fit plots use `performance-calibration-fit-topRanked-*.csv` for the bootstrap data. The forecast driver retains `performance-calibration-topRanked-*.csv` for predictive scores and inverse-WIS weights. An unscored invocation retires matching stale forecast score copies.
- Added MATLAB and Python regression checks for these six changes.
- MATLAB's `runSARSForecast()` fits 56 daily Singapore SARS observations and scores the following 14 days. The example and the annual-origin and reader tests use their own settings, so they work with scoring disabled in the user's forecast options.

## 2.3.0+m12 — unreleased (fit revision m12)

- Refit saved analyses. Both ports enable `adaptiveMultiStart` and `adaptiveThreshold` by default. Disable both for the m11 grid search. The original grid, first-threshold budget, likelihood, AICc and bootstrap rules are unchanged.
- Before refinement, give the zero threshold, the first retained delayed threshold per component count, all local minima and every candidate within 6 AICc units of the grid winner a fresh search. Each search uses `enhancedStarts` (default 60) random starts plus the standard seed. The existing refinement runs on the improved grid.
- Independently verify the winner with another fresh search. Keep the best fully active fit. Warn when verification fails, AICc differs by more than 0.1, or the last onset differs by more than half an observation interval. Inspect `multiStartDiagnostics` and `multiStartDiagnosticsColumns` in the ABC file (stage 1 = enhanced search, stage 2 = verification). The original `coarseRMSES` and the intermediate refinement profile remain available.
- The regression workflow checks m11 and m12 in Python and native MATLAB. GNU Octave checks random streams, rolling scores, fixed-parameter adaptive fits, plot export and ensemble weights. The one-component SpatialWavePredict comparison uses matched starting budgets.

## 2.3.0+m11 — unreleased (fit revision m11)

- Rolling forecasts compare the calibration history before reusing a fit, verify that the screen and every saved rank belong to one run, and require a completion record written after validation. A skipped refit records a reason and produces no scores. Changes confined to later verification observations trigger rescoring.
- Rolling evaluation now retains observed targets after an earlier missing outcome. The score table appends direct WIS and coverage, and the summary appends counts for WIS, paired relative WIS and coverage at each lead. The fit revision is unchanged by this correction.
- Refit saved models. With `method1=0` and `dist1=2`, each rank uses Pearson dispersion around its fitted incidence curve for bootstrap and forecast noise. Set `dispersionMethod` to `legacy` to reproduce the old rolling estimate.
- Ranked and ensemble MAE, MSE and RMSE use the issued nonnegative predictive median. Trajectory files keep the model median and append `predictive_mean`. Recompute forecasts before comparing point scores.
- A missing verification outcome makes running 95% coverage unavailable from that lead onward. Later observations can still be scored individually.

## 2.3.0+m10 — unreleased (fit revision m10)

- Refit saved analyses before forecasting. The seed now selects a different sequence of draws.
- With a fixed seed, the initial search, simulated bootstrap observations, refit starts and forecast noise have independent random streams. Draws for each rank and replicate can be reproduced regardless of task order. Changing the number of refit starts preserves each synthetic dataset for a given fitted distribution.
- Random perturbations use free parameters only. Each bootstrap refit starts from the fitted vector, one perturbed copy and `bootstrapStarts` Latin-hypercube points. Duplicate rows are removed.
- Compare the two public Python runners with `python3 check_spatial_wave.py ../SpatialWavePredict-Toolbox` from the repository root. Run `testSubepidemicReproducibility` from the MATLAB code folder.

## 2.3.0+m9 — unreleased (fit revision m9)

- Bootstrap refits in MATLAB and Python now apply the calibration smoothing rule once to each synthetic series. The stored observations, initial condition and forecast draws stay on their original scale.
- The change affects least squares and absolute deviations when the effective span exceeds one. Poisson and negative-binomial fits use raw counts by default. If smoothed count fitting is explicitly enabled, refits follow that setting too.
- Refit under m9 before computing intervals or forecasts. Run `testBootstrapSmoothing` from the MATLAB code directory or `python -m pytest tests/test_bootstrap_smoothing.py` from the Python directory.

## 2.3.0+m8 — unreleased (fit revision m8)

- Refit previously saved models. Flags 0–2 default to a lower rate limit of 0.0001. For flags 1–5, each capacity must exceed its own initial state. The default upper bound is the smaller of one billion and 1,000 times the larger of one and the sum of absolute calibration counts.
- Set `U.legacyBounds = true` in MATLAB's options_fit_settings.m or pass `fit_settings={"legacyBounds": True}` in Python for the previous nominal bounds. The structural lower limit on each capacity still applies. Explicit overrides remain available within the feasible range.
- Preserve exact zero incidence for residuals and count likelihoods. Only small numerical declines are removed from cumulative trajectories. Larger drops invalidate the trajectory. Both changes also apply during bootstrap refitting and forecasting.
- Added [single-component comparisons with GrowthPredict](docs/single-growth-validation.md) in MATLAB, Octave and Python. The MATLAB benchmark compares parameter estimates, bootstrap intervals and four-week forecasts on three shared time series.

## 2.3.0 — 2026-12-23 (fit revision m7)

- Increased the default `refineMaxRounds` from 5 to 10 in MATLAB and Python. Adaptive refinement still requires `adaptiveThreshold=true`. Existing explicit round limits take precedence.
- Added [threshold and onset sensitivity figures](docs/adaptive-threshold.md). The `plotThresholdSensitivity` function draws an existing local profile. The optional setting with the same name saves a PNG alongside the ABC file during a new fit.
- Added a shared U.S. example, headless graphics tests and checks for parent selection, incomplete fits, stale images and unchanged numerical results. The plotting option does not affect fit reuse. The new fit revision prevents reuse of earlier rankings across the default change.

## 2.2.0 — 2026-12-23 (fit revision m6)

- Optional [adaptive threshold refinement](docs/adaptive-threshold.md) in MATLAB and Python. Set `adaptiveThreshold` to true to search between the original grid points. Each improved minimum replaces its parent before ranking, retaining the original number of ensemble candidates. The existing coarse grid is the default.
- ABC files record the original ranking, adaptive trial history and stopping criteria. A run with adaptive fitting enabled writes two matching CSV files. Fit signatures include the refinement settings. Refit older saved analyses when changing settings or upgrading.
- Regression tests exercise the adaptive search, including a native MATLAB optimization check and portable tests for Octave.
- Example data. The measles (SC) and coronavirus-wastewater files no longer begin with a column of dates written as text, so every bundled file is a header-free numeric matrix; `options_measles_SC` now reads column 1 and `options_covid_wastewater` column 4 (South), the same series as before. Four files are named by the date of their last row, as the forecast driver requires: Congo Ebola (`12-07-2022`), the two YouTube series (`03-26-2020`, `04-25-2020`) and acute lung injury (`02-09-2020`, with the first date corrected to 2019-03-31). `testExampleSnapshots.m` and the Python tests check every example.
- A forecast issued without scores (`getperformance = 0`, or no later observations) now reports the calibration scores of the ensembles; they were NaN.
- `plot_nsubepidemic.m` draws all six growth models. It returned without a curve for models 2, 3 and 4 and had no case for 0 and 5.
- `plotForecast_subepidemicFramework` and `plotFit_subepidemicFramework` return their score matrix (`ranked` in the README) as a full matrix. It was sparse, so printing a value with `fprintf` stopped with an error.
- `testPointForecastMedians.m` no longer names variables `mae` and `mse`, which MATLAB read as the Deep Learning Toolbox functions where that toolbox is installed. `testExampleSnapshots.m` names the configuration and the settings file when a check fails, and refuses an example shadowed by an older copy.
- README: a candidate with `k` parameters needs more than `k + 2` observations for a finite AICc (it said `k + 1`); `datevecend1` can be changed after fitting; the AICc export columns are described with the output files.

## 2.1.0 — 2026-12-10 (fit revision m5)

Changes to fitted numbers since 2.0.1 (fit revision m1):

- **m2** (2026-11-28). The bounds of `r` depend on the growth model. Logistic, Richards and Gompertz fits change; GGM, GLM and GRM fits (`flag1` 0, 1, 2) do not. `U.rBoundsByKernel = false` reproduces the earlier fits.
- **m3** (2026-12-05). AICc uses the complete likelihood of the calibration points after the first one, and counts the residual variance of least squares. The fitted parameters of a candidate do not change. Its AICc does, and with it the ranking of close candidates and the ensemble weights.
- **m4** (2026-12-05). The generalized Richards model (`flag1 = 2`) is `r C^p (1 - (C/K)^a)`, with the exponent on `C/K`. Fits with `flag1 = 2` change; all others do not.
- **m5** (2026-12-09). Negative-binomial fits and bootstrap refits use the conditional likelihood, and the AICc penalty does not count a parameter whose lower and upper bounds are equal. The quick-start AICc of ranked model 1 is 892.135 (892.158 under m3).

Other changes:

- `make_readme_figures.m` (MATLAB) refits the quick start and exports the six README figures with their settings file.
- The MATLAB and Python reference figures were made again with fit revision m5.
- The Python package takes the toolbox version (it was 1.0.0).

## 2.0.1 — 2026-11-26 (fit revision m1)

Tag `2.0.1`. Fits carry a signature (fit revision and settings), added on 2026-11-18.

## 2.0.0 — 2026-11-26

Tag `v2.0.0`.
