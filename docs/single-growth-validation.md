# Comparing one sub-epidemic with GrowthPredict

Run these optional checks from the SubEpiPredict repository root. The comparison uses a separate checkout of [GrowthPredict](https://github.com/gchowell/GrowthPredict-Toolbox). Ordinary SubEpiPredict runs have no GrowthPredict dependency.

## Check the growth equations

In MATLAB Desktop, run the following command and select the GrowthPredict repository or its MATLAB code folder when prompted.

```matlab
results = check_single_growth();
```

For MATLAB batch mode or Octave, supply the actual folder path. If both repositories are siblings with their GitHub names, use the commands below. Replace the relative path if your folders differ.

```matlab
results = check_single_growth('../GrowthPredict-Toolbox');
```

```bash
octave-cli --quiet --eval "results = check_single_growth('../GrowthPredict-Toolbox');"
python3 check_single_growth.py ../GrowthPredict-Toolbox
```

The Python check uses the two source trees and their bundled data. Install their Python dependencies first. Both checks compare seven model mappings and five objectives at fixed parameters, then exercise boundary cases and short fits. The Python check also compares four-step forecasts from independent least-squares fits. Small numerical differences between independent integrations are expected.

| GrowthPredict flag | SubEpiPredict flag | Model |
|---|---|---|
| −1 | 0 with `p = 1` | Exponential |
| 0 | 0 | Generalized growth |
| 1 | 1 | Generalized logistic |
| 2 | 2 | Generalized Richards |
| 3 | 3 | Logistic |
| 4 | 4 | Richards |
| 5 | 5 | Gompertz |

For Gompertz, the benchmark converts each GrowthPredict draw to the SubEpiPredict scale using `r_SP = a_GP` and `K_SP = I0 × exp(r_GP / a_GP)` before computing interval endpoints. Different native bounds can still lead to different fitted curves.

## Run the retrospective benchmark in MATLAB

The [benchmark](../validate_single_growth.m) requires Optimization Toolbox, Global Optimization Toolbox, and Statistics and Machine Learning Toolbox. For parallel local optimization it also requires Parallel Computing Toolbox. Use a clean MATLAB session so identically named functions resolve to the intended toolbox.

First check the workflow with three generalized logistic fits per toolbox and ten refits per fit. The pilot is too small for inference.

```matlab
P = validate_single_growth('pilot');
disp(P.status)
```

For a full run, choose **one** of the following commands. The script can reuse the pilot’s folders. In a batch job, pass `subDir` and `growthDir` explicitly in the options structure.

**Serial**

```matlab
R = validate_single_growth('full');
```

**Parallel local optimization**

```matlab
if isempty(gcp('nocreate')), parpool('local'); end
R = validate_single_growth('full',struct('useParallel',true));
```

Parallelism applies to local optimizer starts. The outer loops over models, windows and bootstrap replicates run sequentially. With one start per bootstrap refit, the speedup can be limited. Reissue the same command to resume from checkpoints saved every ten replicates. Use one MATLAB process per results directory. When switching settings, paths or code, select a new folder with the `out` option.

## Interpret the results

The benchmark embeds weekly counts from the [GrowthPredict input files](https://github.com/gchowell/GrowthPredict-Toolbox/tree/17a0ff30cc91a2d741c408fff68b728fc8f20195/forecasting_growthmodels%20code/input). The cholera series starts after the first 16 zero weeks. All later zeros are retained. Each fit uses the indicated number of weeks and predicts the next four weeks without updating.

| Series | Training lengths in weeks |
|---|---|
| U.S. mpox | 12, 20, 28 |
| Chilean mpox | 12, 20, 32 |
| Cholera | 12, 24, 44 |

The full run plans 63 paired fits with 200 bootstrap replicates per toolbox per fit. Each toolbox retains its own bounds, fits the same raw observations with a fixed first count and generates bootstrap samples from its own fitted curve. The default objective is conditional Poisson. The optional least-squares objective (`method = 0`) also uses Poisson resampling and prediction. This benchmark evaluates individual models without ensemble selection.

Find the outputs in `R.out`, by default `single_growth_results/full`. The manifest contains local paths and source snapshots. Keep it and the checkpoints local.

| Output | What to check |
|---|---|
| `diagnostics.csv` and `exceptions.csv` | Completion, parameter bounds, retries and accepted refits. Both fits must succeed and each side must accept at least 95% of its refits to be scored. |
| `parameters.csv` | Estimates and percentile intervals from accepted bootstrap refits. Wide intervals can overlap despite weak identification. |
| `forecasts.csv` | Observations, fitted projections, medians and 95% prediction intervals including observation noise. |
| `scores.csv` and `scores_by_model.csv` | Mean absolute error, root mean squared error, coverage, width and weighted interval score. Compare scores within each dataset. |

A complete run produces 252 forecasts per toolbox for 36 distinct target weeks, each evaluated with seven models. Interpret `COMPLETE` as a computation status. Check forecast coverage against the observations separately from agreement between the two toolboxes.
