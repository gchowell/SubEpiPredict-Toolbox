# Adaptive onset threshold refinement

Version 2.3.0+m13 · Fit revision `m13`

The default search checks two sources of numerical sensitivity. **Adaptive multistart** tries fresh parameter values at selected thresholds and independently checks the final winner. **Threshold refinement** explores points between grid values for asynchronous models with two or more components.

A threshold is a cumulative count of the preceding component. The corresponding onset is the time that count is reached. Both can change as the model is fitted.

| Search | `adaptiveMultiStart` | `adaptiveThreshold` |
| --- | --- | --- |
| Default m13 search | true | true |
| Fresh starts and verification on the original grid | true | false |
| Threshold refinement alone | false | true |
| Original m11 grid search | false | false |

Keep the same seed and data when comparing runs. Check the [verification flag](#diagnostics) before interpreting differences in onset.

## Try the two-panel figure without fitting

The [included U.S. profile](USA-refinementProfile.csv) preserves the historical m7 example. It contains a grid point and 14 trials from one two-component search. The [validation script](#reproduce-the-local-sensitivity-check) reproduces this local search. Both implementations read the file.

![The original U.S. threshold and onset lie above the local AICc minimum at a threshold of 534.63 and an onset around day 21.26.](images/threshold-sensitivity.png)

Start MATLAB in the repository root.

```matlab
cd('ensemble n-subepidemic code v1.0')
fig = plotThresholdSensitivity(fullfile('..','docs','USA-refinementProfile.csv'));
```

With the Python package installed, run this from the repository root.

```python
import matplotlib.pyplot as plt
import subepipredict as sp

fig = sp.plotThresholdSensitivity("docs/USA-refinementProfile.csv")
plt.show()
```

### Reading the panels

Both panels show the same fitted candidates. The left panel varies the threshold and the right panel shows the corresponding activation time of the last component. The open square marks the grid fit used to start refinement, including any improvement from fresh starts. The orange diamond marks the selected fit. A square surrounding a diamond means the grid point was retained. The second onset is shown for two components. For larger models the right panel uses the latest activation. The horizontal units follow the time vector, so one observation interval in this example is one day.

AICc differences use the selected fit **within this local search** as the reference. The dashed line at 2 is a visual guide. It does not define a confidence interval or establish how many components the data identify. The figure excludes failed, partially active and nonfinite trials. Connecting lines are omitted across incomplete searches and in any panel where the horizontal coordinate reverses or repeats in threshold order.

### Choose a different minimum

By default, the function shows the local winner with the lowest AICc among all refined component counts. Exact ties favor fewer components and then the lower coarse threshold. This can differ from the overall model winner, for example when a single component fits best. The figure never merges distinct local searches.

Both functions accept an ABC MAT file, a profile CSV, an object with a `refinementProfile` field or the nine-column matrix. You can pass a component count and its original **parent** threshold to select a particular search. Use the unrounded value from the summary. An empty profile returns no figure. A missing match in a nonempty profile raises an error.

In MATLAB, load an ABC file into `S` as in the [U.S. example](#fit-the-us-example). The following code plots the first local search and exports a PNG without opening a window.

```matlab
if ~isempty(S.refinementSummary)
    n = S.refinementSummary(1,1);
    parent = S.refinementSummary(1,2);
    [fig,rows] = plotThresholdSensitivity(S,n,parent,'off');
    print(fig,'chosen-profile.png','-dpng','-r160')
    close(fig)
end
```

In Python, use the screen returned by the fit driver.

```python
if len(fit.screen.refinementSummary):
    n, parent = fit.screen.refinementSummary[0, :2]
    fig = sp.plotThresholdSensitivity(fit.screen, int(n), parent)
    fig.savefig("chosen-profile.png", dpi=160)
    plt.close(fig)
```

### Automatic export

The MATLAB examples enable `plotThresholdSensitivity` and `adaptiveThreshold`. In Python, `sp.example_settings()` enables both for the U.S. example. Each newly saved screen with at least one local profile writes a PNG ending in `-thresholdSensitivity.png` alongside the ABC file. This works with interactive plotting disabled. The export closes its own figure, so subsequent forecast or bootstrap plots cannot remove the image. In Python, `fit.screen.sensitivityFile` gives the path or `None`.

Plotting alone never activates the adaptive search. The plot setting is excluded from fit signatures and changing it does not refit a cached rolling forecast. Plot the existing ABC file directly in that case. When a new screen replaces the same ABC file, its previous automatically generated PNG is replaced or removed. Keep other exports under distinct filenames. If graphics export fails, the toolbox warns and keeps the numerical fit.

## Run the included checks

The [regression workflow](../.github/workflows/regression.yml) runs Python, Octave and MATLAB R2024a jobs on pushes and pull requests when GitHub Actions is enabled. It also supports manual runs. Check the MATLAB job for the result from the native optimizer before tagging the release.

The small regression example has 16 observations, two constant growth rates of 2, and a known second onset at time 3.5. Both MATLAB and Python use the same observations. The fixed-rate test converges in five rounds. It moves the selected threshold from 8.066667 to 7.956250 and the onset from 3.533333 to 3.478125. The conditional Poisson AICc moves from 49.065439 to 49.064567. This tiny score change is a numerical test, with no claim of a meaningful statistical difference.

In MATLAB, start a clean session at the repository root. The first test uses fixed rates and also runs an independent scalar optimization. The second exercises the toolbox's native MultiStart and fmincon path with a free second rate. The third checks the two panels and file formats. These tests use temporary folders and restore the working directory. The native test requires Optimization Toolbox and Global Optimization Toolbox. Statistics and Machine Learning Toolbox provides Latin hypercube starts.

```matlab
cd('ensemble n-subepidemic code v1.0')
testAdaptiveThreshold(false,true)
testAdaptiveThresholdNative()
testThresholdSensitivity()
```

In Python, run from the repository root in a virtual environment.

```bash
python -m pip install -e './python[test]'
python -m pytest -q python/tests/test_adaptive_threshold.py python/tests/test_threshold_sensitivity.py
```

For GNU Octave, run the portable diagnostic from the repository root.

```bash
cd 'ensemble n-subepidemic code v1.0'
GNUTERM=pngcairo octave-cli --quiet --no-init-file --eval "testAdaptiveThreshold(false,true); testThresholdSensitivity(); testEnsembleWeightRules();"
```

The PNG checks require a graphics toolkit, fonts and PNG support. For example, the Linux CI job installs gnuplot, Ghostscript and FreeFont. To omit the graphics checks, run `testAdaptiveThreshold()` alone. Octave exercises the screen with fixed parameters and a separate bounded scalar check of the objective. On an Octave build without SUNDIALS IDA support the simulator warns and uses ode45 for nonstiff diagnostics. Use a build with ode15s for stiff integration. The full MATLAB workflow still requires MATLAB-specific products and table support.

## Fit the U.S. example

Refit before forecasting after upgrading to m13 or changing search settings. Compare the [archived runs](../README.md#output-files) for each setting. Use separate working directories for simultaneous fits. Rolling forecasts check the fit signature, calibration data and completion record before reusing a fit.

### MATLAB

The shipped `options_fit_settings.m` already includes these assignments. If you maintain your own override file, check the values before fitting.

```matlab
U.adaptiveMultiStart = true;
U.enhancedStarts = 60;
U.adaptiveThreshold = true;
U.plotThresholdSensitivity = true;
```

Run the example from the MATLAB code folder. The pattern below assumes the bundled example, one configuration per output folder and one origin. The area is column 52.

```matlab
which options -all
[~,area,stamp,region,disease,measure] = options();
assert(area==52 && strcmp(stamp,'05-11-2020') && strcmp(region,'USA') && ...
       strcmp(disease,'coronavirus') && strcmp(measure,'deaths'), ...
       'Use the options.m in the original MATLAB folder of this release.')
if ~isfolder('output'), mkdir('output'); end
fit = Run_Fit_subepidemicFramework(52,'05-11-2020');
assert(fit.success, 'The U.S. fit was skipped.')
files = dir(fullfile(fit.archiveDir,'ABC-ensem-*-state-52-05-11-2020-*.mat'));
assert(numel(files)==1,'Select one ABC file for this origin and configuration.')
S = load(fullfile(files(1).folder,files(1).name));
disp(S.coarseRMSES(1,:))
disp(full(S.RMSES(1,:)))
disp(array2table(S.multiStartDiagnostics,'VariableNames',S.multiStartDiagnosticsColumns))
disp(array2table(S.refinementSummary,'VariableNames',S.refinementSummaryColumns))
[ranked,ensembles,baseline,byHorizon] = plotForecast_subepidemicFramework(52,'05-11-2020',4,-1,fit.runId);
```

### Python

Use the editable installation above. Setting `useParallel` is optional. Use a main guard when running a Python script with process-based parallelism.

```python
from pathlib import Path
import subepipredict as sp

out = Path("output-adaptive-US")
out.mkdir(exist_ok=False)
settings = dict(adaptiveMultiStart=True, enhancedStarts=60,
                adaptiveThreshold=True, plotThresholdSensitivity=True)
kw = dict(fit_settings=settings, output_dir=str(out), plot=False)
fit, = sp.Run_Fit_subepidemicFramework(52, "05-11-2020", **kw)
print(fit.screen.coarseRMSES[0], fit.RMSES[0])
print(fit.screen.multiStartDiagnosticsColumns)
print(fit.screen.multiStartDiagnostics)
print(fit.screen.refinementSummaryColumns)
print(fit.screen.refinementSummary)
print(fit.screen.sensitivityFile)
ranked, ensembles, baseline, by_horizon = sp.plotForecast_subepidemicFramework(
    52, "05-11-2020", 4, -1, **kw)
```

### Reproduce the local sensitivity check

The historical m7 check rescored two archived m5 fits against the raw observations and fitted the right neighbor. The script refines that bracket and checks the selected score and onset against the profile. It bypasses the new multistart and verification steps. Run these commands from the repository root after the editable installation.

```bash
python python/docs/validation/adaptive_threshold_us.py --rounds 5
python python/docs/validation/adaptive_threshold_us.py --figure us.png --profile us-profile.csv
```

The two-component U.S. example uses the 75 daily observations through May 11, 2020. The bracket extends from 0 to 2280.607207. Time is measured from the first observation, which is day 0. Results from Python 3.12 with SciPy 1.17 are given below. Small differences may occur with different solvers.

| Search | Selected threshold | Second onset in days | AICc | Reason for stopping |
| --- | ---: | ---: | ---: | --- |
| Original fit | 1140.553604 | 24.725753 | 892.134890 | Original grid |
| One round | 570.276802 | 21.557682 | 890.810900 | First pair of probes |
| Five rounds allowed | 534.634502 | 21.256136 | 890.805859 | Round limit |
| Ten rounds allowed | 534.634502 | 21.256136 | 890.805859 | Both tolerances met in round 7 |

The estimated onset moved 3.47 days earlier while the AICc improved by 1.33. The selected solution was stable under the higher round limit. Nearby alternatives still fit nearly as well. For example, the probe at 285.138401 gave onset day 18.42 and AICc 891.12. Numerical stability in this bracket gives limited information about how precisely the data identify onset. This check addresses one local minimum only. Use the full fitting commands above to rerank the complete grid and generate forecasts.

For simulation studies, retain the stop codes and prespecify a larger round budget for a sensitivity analysis. Compare the same series and seeds. A stop code of 2 deserves a check with a higher budget even when the latest improvement in AICc is small.

## Controls and cost

| Setting | Default | Effect |
| --- | --- | --- |
| `adaptiveMultiStart` | true | Refit selected grid candidates and independently verify the winner. |
| `enhancedStarts` | 60 | Number of fresh Latin hypercube starts per additional search, plus the standard seed. Positive integer. |
| `adaptiveThreshold` | true | Search between grid points after the initial fit and any multistart updates. |
| `refineMaxMinima` | 3 | Maximum local minima to refine per component count. |
| `refineMaxRounds` | 10 | Maximum bisection rounds per minimum. |
| `refineAICcTol` | 0.01 | Maximum improvement in a round for early stopping. |
| `refineOnsetTol` | 0.1 | Maximum shift in last activation time from the previous center across all probes in the round. |
| `plotThresholdSensitivity` | false in the library, true in the MATLAB examples and asynchronous Python presets | Export a PNG for the best local profile when available. |

With the defaults, selecting *k* candidates adds *k* + 1 batches of 60 random starts, including the final verification batch. Each batch also includes the standard seed and drops duplicate vectors. Separately, refinement allows up to 60 new threshold fits per eligible component count (3 minima × 10 rounds × 2 probes). These fits use nearby solutions as starting points. They do not each draw 60 new starts.

### Search order

1. **Fit the grid.** Keep only candidates whose components all activate during calibration. Thresholds already met at the start share the zero representative. Either adaptive switch also removes repeated thresholds on degenerate grids.
2. **Refit selected candidates.** Select from the original ranking once. Include zero and the first retained delayed threshold for each applicable component count, every local AICc minimum and every candidate within 6 AICc units of the overall best. Each gets a fresh batch. Only a fully active fit with a strictly lower finite AICc can replace the previous fit.
3. **Refine the updated grid.** Within each eligible component count, order local minima by AICc, then by threshold. Boundary points can qualify. A tied plateau contributes its left edge. Invalid grid points separate neighboring minima. The cap `refineMaxMinima` applies only to this step.
4. **Narrow each bracket.** Start with neighboring grid points and use zero and the final cumulative smoothed count as outer bounds. Probe the midpoint on each available side, skipping thresholds that duplicate time-zero activation. Refit from the current best, valid neighbors and the standard seed. Move only on strict improvement and narrow the bracket around the best point. Stop when all probes are valid and both tolerances are met, the round limit is reached or no midpoint remains. On the standard time axis, `refineOnsetTol` uses observation intervals.
5. **Verify the winner.** Refit the leading candidate at its selected threshold with an independent batch. Keep the better valid solution. A failed or partial fit, an absolute AICc difference above 0.1, or a last-onset difference above half the median observation interval triggers `SubEpiPredict:UnstableOptimization`. The test also flags a large improvement because the two fits disagree.

Each candidate keeps one slot. Ranking, bootstrap and ensemble calculations use the final parameters and AICc. The search applies the same parameter bounds, likelihood and penalty throughout.

## Diagnostics

Inspect the ABC MAT file or the Python fit result. In Python, `fit.RMSES` and `fit.PS` contain the final ranking and parameters. The remaining fields below are in `fit.screen`.

| Field | Meaning |
| --- | --- |
| `coarseRMSES` | Original ranking before either adaptive step. Columns give component count, threshold and AICc. |
| `RMSES`, `PS`, `rankingComponents` | Final sorted ranks, matching parameter vectors and AICc fit and penalty terms. |
| `thresholdDiagnostics`, `fitDiagnostics` | Original grid evaluations, including failed and partially active candidates. |
| `refinementSettings` | Seven numerical search settings. The plot switch is separate. |
| `multiStartDiagnostics` | Stage 1 records each extra grid search. Stage 2 compares the winner with the independent fit. Empty when `adaptiveMultiStart` is off. |
| `refinementProfile` | Round 0 records the parent after any stage 1 update. Each subsequent row records a probe. The selected row marks the local winner before stage 2. |
| `refinementSummary` | One row per local search. Stop code 1 means both tolerances were met, 2 means the round limit was reached and 3 means no further midpoint was available. |

The column names in `multiStartDiagnosticsColumns` identify the candidate, AICc and last onset before and after each trial, the active component count and the flags `valid`, `improved` and `stable`. Only stage 2 assigns `stable`. A value of 1 confirms agreement under the numerical tolerances. For 0, inspect both solutions and repeat with a larger budget or different seed. Check `improved` to see which fit was retained. A verification improvement can make the final score lower than the selected profile point.

Threshold refinement writes `-refinementProfile.csv` and `-refinementSummary.csv` next to the ABC file. A run with refinement disabled clears old rows at the same filenames. Synchronous and single-component models have no threshold probes but still receive extra starts and verification when enabled.

## Interpretation

Numerical agreement alone cannot establish a unique decomposition or a global optimum. A flat profile can support substantially different onset times. Since fitting re-estimates the growth parameters, different thresholds can also map to similar onset times.

For simulation studies, retain the original and final rankings, diagnostics, seed and search budget. The bootstrap conditions on the selected count and threshold. To measure selection stability, rerun the entire search for each independent simulated series.
