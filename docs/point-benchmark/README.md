# Compare issued point forecasts across toolboxes

Use this benchmark for one outcome, location, reporting frequency and forecast origin at a time. It scores the exported `predictive_median` from each single-model, ranked or ensemble trajectory against the same held-out observations. Existing performance reports continue to use the toolbox's native `point_forecast`.

## Try the bundled example

From the repository root, with the Python package installed:

```python
from pathlib import Path
from subepipredict import benchmark_point_scores

d = Path("docs/point-benchmark")
files = [d / "time-forecast.csv", d / "calendar-forecast.csv"]
scores = benchmark_point_scores(d / "truth.csv", files, [2, 1])
print(scores["n_targets"], scores["benchmark_mae"], scores["benchmark_mse"])
```

From the repository root in MATLAB or GNU Octave:

```matlab
addpath('ensemble n-subepidemic code v1.0')
d = fullfile('docs', 'point-benchmark');
files = {fullfile(d, 'time-forecast.csv'), fullfile(d, 'calendar-forecast.csv')};
s = benchmarkPointScores(fullfile(d, 'truth.csv'), files, [2 1]);
disp(s.n_targets); disp(s.benchmark_mae); disp(s.benchmark_mse);
```

The two synthetic files include two and one leading calibration rows, respectively. Of six requested targets, three have an observation and both forecasts. In truth-file order, those are rows 1, 3 and 6. The observed values are 0, 12 and 9.

| File | Issued medians on the three shared targets | Benchmark MAE | Benchmark MSE |
| --- | --- | ---: | ---: |
| time-forecast.csv | 1, 9, 14 | 3 | 35/3 |
| calendar-forecast.csv | 0, 14, 8 | 1 | 5/3 |

For the calendar file, scoring its native `point_forecast` on these same three targets gives MSE 3. Both implementations use the issued median for the benchmark.

## Use your own trajectories

1. Choose trajectory CSVs from runs predicting the same series at the same frequency from the same origin. Use one file per model or ensemble. You can score files from all four toolboxes with a single installation. Record the model order and the number of leading calibration **data rows** in each export (exclude the header). Pass zero for a file that already contains forecast rows only.
2. Make a numeric verification CSV with one row per target to evaluate, in the order you want to inspect. Put the observed outcome from the chosen evaluation snapshot in `data`. Include the target columns used in the trajectories. The example [truth.csv](truth.csv) maps numeric time to full calendar dates and allows the two formats to be compared. Restrict the verification table to the desired horizon.
3. The function matches numeric keys by exact value. In order of preference it uses shared `target_id`, full `year,month,day`, `time`, or annual `year`. Use the same numeric time origin and units. For an export containing only month/day, a sequential annual index, or missing future time labels, recover the dates from the run metadata and add matching numeric `target_id` values to copies of the files as needed. For pre-existing trajectories without a `predictive_median` column, regenerate the export from the saved run. Duplicate keys raise an error.
4. Read `benchmark_mae` and `benchmark_mse` in file order. Each is the mean error over the rows selected by `used` (absolute error for MAE and squared error for MSE). Blank or nonfinite observations, absent targets, and nonfinite forecasts remove that target for **every** model. Zero observations and forecasts are valid. Report `n_targets` alongside the number requested. Scoring stops if no targets are shared.

The result also contains `files`, `observed`, and the aligned `predictive_median` matrix, with one column per input file and one row per verification target. For repeated forecasts, run each origin separately and retain these matched rows when summarizing across origins.
