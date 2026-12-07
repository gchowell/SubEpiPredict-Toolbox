"""Score issued predictive medians from forecast trajectory CSVs on common targets."""
import csv
from numbers import Integral

import numpy as np


def _read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        names = [name.strip() for name in next(reader, [])]
        if not names or len(set(names)) != len(names):
            raise ValueError(f"{path}: expected unique column names")
        rows = [row for row in reader if row]
    if any(len(row) != len(names) for row in rows):
        raise ValueError(f"{path}: inconsistent number of CSV fields")
    return names, rows


def _column(names, rows, name):
    if name not in names:
        raise ValueError(f"Missing column {name!r}")
    idx = names.index(name)
    return np.array([float(row[idx]) if row[idx].strip() else np.nan for row in rows])


def _target_keys(names, truth_names):
    for keys in (("target_id",), ("year", "month", "day"), ("time",), ("year",)):
        if keys == ("year",) and ("month" in names or "day" in names):
            continue
        if all(key in names and key in truth_names for key in keys):
            return keys
    raise ValueError("No shared target key. Supply time, year/month/day, annual year, or target_id.")


def _keyed_rows(names, rows, keys, *, require_all):
    columns = [_column(names, rows, name) for name in keys]
    indices = {}
    for i, key in enumerate(zip(*columns)):
        if not np.all(np.isfinite(key)):
            if require_all:
                raise ValueError("Verification targets must have finite keys")
            continue
        if key in indices:
            raise ValueError(f"Duplicate target {key} in {keys}")
        indices[key] = i
    return indices


def benchmark_point_scores(truth_file, forecast_files, calibration_rows):
    """Compare files from one series, frequency and origin on the same held-out targets.

    truth_file has 'data' and numeric target keys. forecast_files are issued trajectory
    CSVs in model order. Each calibration_rows entry counts leading calibration data
    rows in its file. Results follow truth row order (rows) and file order (columns).
    The 'used' mask selects exactly the rows averaged for every model.
    """
    if isinstance(forecast_files, (str, bytes)):
        raise ValueError("Pass forecast_files as a sequence of paths")
    files = list(forecast_files)
    counts = list(calibration_rows)
    if not files or len(counts) != len(files):
        raise ValueError("Supply one calibration row count per forecast file")

    truth_names, truth_rows = _read_csv(truth_file)
    observed = _column(truth_names, truth_rows, "data")
    predictions = np.full((len(observed), len(files)), np.nan)
    for j, (path, count) in enumerate(zip(files, counts)):
        names, rows = _read_csv(path)
        if (isinstance(count, (bool, np.bool_)) or not isinstance(count, Integral)
                or not 0 <= count <= len(rows)):
            raise ValueError(f"{path}: invalid calibration row count")
        rows = rows[count:]
        median = _column(names, rows, "predictive_median")
        keys = _target_keys(names, truth_names)
        truth_index = _keyed_rows(truth_names, truth_rows, keys, require_all=True)
        forecast_index = _keyed_rows(names, rows, keys, require_all=False)
        for key, i in truth_index.items():
            if key in forecast_index:
                predictions[i, j] = median[forecast_index[key]]

    used = np.isfinite(observed) & np.isfinite(predictions).all(axis=1)
    if not used.any():
        raise ValueError("No shared held-out targets with finite observations and forecasts")
    errors = predictions[used] - observed[used, None]
    return {
        "files": files,
        "observed": observed,
        "predictive_median": predictions,
        "used": used,
        "n_targets": int(used.sum()),
        "benchmark_mae": np.mean(np.abs(errors), axis=0),
        "benchmark_mse": np.mean(errors ** 2, axis=0),
    }
