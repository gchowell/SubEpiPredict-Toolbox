# Adaptive onset threshold refinement

Version 2.2.0 · Fit revision m6

Use this option to check whether the timing of an inferred sub-epidemic depends on the spacing of the threshold grid. The original grid search remains the default. Refinement applies to asynchronous fits with at least two components.

## Run the included checks

The [regression workflow](../.github/workflows/regression.yml) runs Python, Octave and MATLAB R2024a jobs on pushes and pull requests when GitHub Actions is enabled. It also supports manual runs. Check the MATLAB job for the result from the native optimizer before tagging the release.

The small regression example has 16 observations, two constant growth rates of 2, and a known second onset at time 3.5. Both MATLAB and Python use the same observations. With five rounds the fixed-rate test moves the selected threshold from 8.066667 to 7.956250 and the onset from 3.533333 to 3.478125. The conditional Poisson AICc moves from 49.065439 to 49.064567. This tiny score change is a numerical test, with no claim of a meaningful statistical difference.

In MATLAB, start a clean session at the repository root. The first test uses fixed rates and also runs an independent scalar optimization. The second exercises the toolbox's native MultiStart and fmincon path with a free second rate. Both create temporary folders and restore the working directory. The native test requires Optimization Toolbox and Global Optimization Toolbox. Statistics and Machine Learning Toolbox provides Latin hypercube starts.

```matlab
cd('ensemble n-subepidemic code v1.0')
testAdaptiveThreshold()
testAdaptiveThresholdNative()
```

In Python, run from the repository root in a virtual environment.

```bash
python -m pip install -e './python[test]'
python -m pytest -q python/tests/test_adaptive_threshold.py
```

For GNU Octave, run the portable diagnostic from the repository root.

```bash
cd 'ensemble n-subepidemic code v1.0'
octave-cli --quiet --no-init-file --eval "testAdaptiveThreshold(); testEnsembleWeightRules();"
```

Octave exercises the screen with fixed parameters and a separate bounded scalar check of the objective. On an Octave build without SUNDIALS IDA support the simulator warns and uses ode45 for nonstiff diagnostics. Use a build with ode15s for stiff integration. The full MATLAB workflow still requires MATLAB-specific products and table support.

## Fit the U.S. example

Use a clean working copy or a distinct output folder for each experiment. The settings change the fit but the rank filenames retain their historical layout. A forecast uses saved ranks. Fit again after changing a setting, including when switching back to the original grid. Rolling fits compare the m6 signature and the five search controls.

### MATLAB

In the MATLAB code folder, uncomment the following line in `options_fit_settings.m` after `U = struct();`.

```matlab
U.adaptiveThreshold = true;
```

Run the example from the MATLAB code folder. The pattern below assumes the bundled example, one configuration per output folder and one origin. The area is column 52.

```matlab
if ~isfolder('output'), mkdir('output'); end
Run_Fit_subepidemicFramework(52,'05-11-2020')
files = dir(fullfile('output','ABC-ensem-*-state-52-05-11-2020-*.mat'));
assert(numel(files)==1,'Select one ABC file for this origin and configuration.')
S = load(fullfile(files(1).folder,files(1).name));
disp(S.coarseRMSES(1,:))
disp(full(S.RMSES(1,:)))
disp(array2table(S.refinementSummary,'VariableNames',S.refinementSummaryColumns))
[ranked,ensembles,baseline,byHorizon] = plotForecast_subepidemicFramework(52,'05-11-2020',4,-1);
```

### Python

Use the editable installation above. Setting `useParallel` is optional. Use a main guard when running a Python script with process-based parallelism.

```python
from pathlib import Path
import subepipredict as sp

out = Path("output-adaptive-US")
out.mkdir(exist_ok=False)
settings = dict(adaptiveThreshold=True, refineMaxRounds=5, refineMaxMinima=3,
                refineAICcTol=0.01, refineOnsetTol=0.1)
kw = dict(fit_settings=settings, output_dir=str(out), plot=False)
fit, = sp.Run_Fit_subepidemicFramework(52, "05-11-2020", **kw)
print(fit.screen.coarseRMSES[0], fit.RMSES[0])
print(fit.screen.refinementSummaryColumns)
print(fit.screen.refinementSummary)
ranked, ensembles, baseline, by_horizon = sp.plotForecast_subepidemicFramework(
    52, "05-11-2020", 4, -1, **kw)
```

### Reproduce the local sensitivity check

For a shorter Python check, use the archived m5 fits for the two leading thresholds. The script reproduces their AICc values against the raw bundled data, fits the right neighbor and calls the toolbox refinement routine on that bracket. The last step independently evaluates the selected parameters and checks the score and onset against the profile. From the repository root, run both commands after the editable installation.

```bash
python python/docs/validation/adaptive_threshold_us.py
python python/docs/validation/adaptive_threshold_us.py --rounds 10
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
| `adaptiveThreshold` | false | Set true to refine after the original sweep. |
| `refineMaxMinima` | 3 | Maximum distinct local minima per component count. Positive integer. |
| `refineMaxRounds` | 5 | Maximum bisection rounds per minimum. Positive integer. |
| `refineAICcTol` | 0.01 | Maximum remaining improvement in a round for early stopping. Finite and nonnegative. |
| `refineOnsetTol` | 0.1 | Maximum change in last activation time across the valid probes relative to the previous center. Finite and nonnegative. |

The defaults allow up to 30 additional threshold fits per eligible component count. The standard time axis uses observation intervals. A tolerance of 0.1 means 0.1 day for daily observations or 0.1 week for weekly data. A custom time axis uses its own units.

1. Complete the original screen. Keep the original grid, parameter bounds, likelihood, AICc penalty and full-activation rule. In adaptive mode remove exact duplicates on degenerate grids. Thresholds already met at the start use the existing zero representative.
2. Within each component count, select local minima of finite AICc in threshold order. Boundary points can qualify. The left edge represents a tied plateau. Order minima by AICc, breaking ties by lower threshold. An invalid grid point is a search boundary.
3. Bracket each selected point using its neighboring grid points. The outer bounds are zero and the final cumulative smoothed count. Probe the midpoint on each available side. If a midpoint duplicates activation at time zero, bisect the remaining positive interval.
4. At each new threshold reoptimize the continuous parameters using the current best fit, feasible neighboring solutions and the standard seed, omitting duplicate start vectors. Adaptive trials use one multistart pass without extra random retries. A failed, partially active or nonfinite trial cannot replace a fit.
5. Move to the best strict improvement. Narrow the bracket to the adjacent tested thresholds around the new center. A tie keeps the current center. Early stopping requires both tolerances and a round of valid probes. The search also stops at the round limit or when there is no representable new midpoint.
6. Replace the original minimum only if its score improved, preserving its parameter vector and likelihood terms together. Sort again and pass these ranks to the existing bootstrap, forecast and ensemble code. Each local minimum keeps a single slot. Neighboring coarse models remain eligible. Ensemble membership and weights can change when scores change.

## Diagnostics

The screen object in Python and the ABC MAT file in both implementations include the same outputs.

| Field | Meaning |
| --- | --- |
| `coarseRMSES` | Initial ranking before refinement. Columns give count, threshold and AICc. |
| `RMSES`, `PS`, `rankingComponents` | Final sorted ranks, matched parameter vectors, and AICc fit and penalty terms. Python returns the first two in the fit result. |
| `thresholdDiagnostics`, `fitDiagnostics` | Original grid evaluations, including failed or partially active candidates. |
| `refinementSettings` | Five controls used for the run. |
| `refinementProfile` | One row per parent and per new trial. Round 0 identifies the parent. A successful solve may still have too few active components. Invalid trials have missing AICc and onset. The selected flag marks one final winner per parent. |
| `refinementSummary` | One row per local search. Stop code 1 means both tolerances were met, 2 means the maximum rounds were used and 3 means no further midpoint was available. |

Each adaptive screen writes companion files ending in `-refinementProfile.csv` and `-refinementSummary.csv` next to the ABC MAT file. A disabled run using the same filenames clears any existing companion rows. No new CSV files are required for an ordinary coarse-only run. For synchronous and one-component analyses, the adaptive tables contain no trials.

### Plot a local onset profile

For the two-component case the last activation is the second onset. For three or more components it is the last component's onset. The following examples show the evaluated local regions for one component count, including their parent points. Delta AICc is relative to the best final fit of that count. The horizontal scale is elapsed observation time when the first time value is zero.

```matlab
P = array2table(S.refinementProfile,'VariableNames',S.refinementProfileColumns);
k = 2;
keep = P.nCandidate==k & isfinite(P.AICc);
best = min(full(S.RMSES(S.RMSES(:,1)==k,3)));
scatter(P.lastOnset(keep),P.AICc(keep)-best,28,P.round(keep),'filled')
xlabel('Last onset (observation intervals)')
ylabel('Delta AICc within component count')
colorbar
```

```python
import matplotlib.pyplot as plt
import numpy as np

p = fit.screen.refinementProfile
k = 2
keep = (p[:, 0] == k) & np.isfinite(p[:, 4])
best = fit.RMSES[fit.RMSES[:, 0] == k, 2].min()
plt.scatter(p[keep, 5], p[keep, 4] - best, c=p[keep, 2])
plt.xlabel("Last onset (observation intervals)")
plt.ylabel("Delta AICc within component count")
plt.colorbar(label="Round")
plt.show()
```

## Interpretation

Refinement addresses spacing in the numerical search. It cannot establish a unique epidemiological decomposition or guarantee the global optimum. A flat profile can support materially different onset times. Different thresholds can also map to similar times because the growth parameters are re-estimated. Treat the profiles as sensitivity diagnostics. They are neither confidence intervals nor posterior probabilities.

Before a large simulation study, record both rankings, the change in last onset, stop codes, number of trials, activation status and seed. Check stability across seeds and budgets. The existing bootstrap still conditions on each selected count and threshold. To measure selection stability, rerun the entire selection pipeline on each independent simulated series.
