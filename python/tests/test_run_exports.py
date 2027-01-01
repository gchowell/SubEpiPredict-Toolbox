"""Regression checks for preserved output, archived fit IDs and the two calibration distributions."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

import subepipredict as sp


@pytest.fixture
def case(tmp_path):
    y = [2, 3, 3, 5, 8, 10, 12, 15, 19, 24, 22, 20, 18, 16, 12, 8, 5, 3, 3, 2]
    np.savetxt(tmp_path / "daily-demo-cases-test-01-20-2020.txt", y, fmt="%d")
    np.savetxt(tmp_path / "daily-demo-cases-test-01-23-2020.txt", y + [3, 2, 2], fmt="%d")
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="test",
        DT=1, datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 23], caddate1="01-20-2020",
        smoothfactor1=1, calibrationperiod1=20, method1=0, dist1=0, flag1=sp.GGM,
        npatches_fixed=2, onset_fixed=1, topmodelsx=2, numstartpoints=1, B=10,
    )
    return dict(options=opts, input_dir=tmp_path, output_dir=tmp_path / "output", plot=False,
                fit_settings=dict(rLB=2, rUB=2, pLB=0, pUB=0, useParallel=False, rngSeed=1))


def one(folder, pattern):
    path, = Path(folder).glob(pattern)
    return path


def manifest(folder):
    folder = Path(folder)
    info = json.loads((folder / "manifest.json").read_text())
    assert info["fitRevision"] == sp.__version__.split("+")[1]
    assert sorted(info["files"]) == sorted(f.name for f in folder.iterdir() if f.name != "manifest.json")
    return info


def test_two_windows_and_a_seed_change_keep_every_fit_and_trajectory(case):
    output = case["output_dir"]
    saved = {}
    ids = []
    for period, seed in [(20, 1), (14, 1), (14, 2)]:
        kw = dict(case, options=case["options"].replace(calibrationperiod1=period),
                  fit_settings=dict(case["fit_settings"], rngSeed=seed), verbose=False)
        fit = sp.Run_Fit_subepidemicFramework(**kw)[0]
        ids.append(fit.fitRunId)
        fit_dir = Path(fit.archiveDir)
        info = manifest(fit_dir)
        assert info["fitSignature"]["settings"]["rngSeed"] == seed
        assert info["calibrationperiod1"] == period
        assert info["fitRunId"] == sp.load_mat(one(fit_dir, "complete-*.mat")).fitRunId
        sp.plotForecast_subepidemicFramework(1, "01-20-2020", 3, -1, **kw)
        folder = one(output / "runs" / fit.fitRunId, "forecast-*")
        info = manifest(folder)
        assert info["scored"] and info["fitRunId"] == fit.fitRunId
        assert info["calibrationperiod1"] == period and info["horizon"] == 3
        trajectory = one(folder, "ranked(1)-*.csv")
        assert len(sp.readtable(trajectory)[1]) == period + 3
        for path in (trajectory, one(fit_dir, "modified*-rank-1.mat")):
            saved[path] = path.read_bytes()
    assert len(set(ids)) == 3 and len(saved) == 6
    assert all(p.read_bytes() == data for p, data in saved.items())


def test_separate_bootstrap_and_predictive_calibration_and_unscored_reissue(case):
    out = case["output_dir"]
    kw = dict(case, verbose=False)
    fit = sp.Run_Fit_subepidemicFramework(**kw)[0]
    root = out / "runs" / fit.fitRunId
    kept = sp.options_forecast().replace(deletetempfiles=0)
    sp.plotForecast_subepidemicFramework(1, "01-20-2020", 3, 2, options_forecast=kept, **kw)
    scored = one(root, "forecast-*")
    assert manifest(scored)["calibrationDistribution"] == "predictive draws"
    assert len(list(scored.glob("Forecast-*.mat"))) == 2
    predictive = one(out, "performance-calibration-topRanked-*.csv")
    previous = predictive.read_bytes()
    weights = one(out, "ensemble-weights(2)*.csv")
    with weights.open() as stream:
        rows = list(csv.DictReader(stream))
    wis = sp.readtable(predictive)[1][:, 4]
    np.testing.assert_allclose(wis, [float(row["calibration_wis"]) for row in rows])
    np.testing.assert_allclose((1 / wis) / sum(1 / wis), [float(row["weight"]) for row in rows])

    returned = sp.plotFit_subepidemicFramework(**kw)
    diagnostic = one(out, "performance-calibration-fit-topRanked-*.csv")
    np.testing.assert_allclose(sp.readtable(diagnostic)[1], returned)
    assert predictive.read_bytes() == previous
    assert manifest(one(root, "diagnostics-*"))["calibrationDistribution"] == "bootstrap samples"
    diagnostic_bytes = diagnostic.read_bytes()
    sp.plotForecast_subepidemicFramework(1, "01-20-2020", 3, 2,
                                        options_forecast=sp.options_forecast().replace(getperformance=0), **kw)
    assert diagnostic.read_bytes() == diagnostic_bytes
    assert len(list(scored.glob("performance-forecasting-*.csv"))) == 3
    assert not list(out.glob("performance-forecasting-*.csv"))
    other, = (p for p in root.glob("forecast-*") if p != scored)
    assert not manifest(other)["scored"] and not list(other.glob("performance-forecasting-*.csv"))
    assert (scored / predictive.name).read_bytes() == previous
    assert not list(out.glob("Forecast-*.mat"))


def test_rolling_archives_are_independent_and_point_to_issued_forecasts(case):
    def run():
        return sp.subepidemicRollingForecast(["01-20-2020"], 3, 1, -1, quiet=True, **case)

    first = run()
    original = Path(first.scoresFile).read_bytes()
    latest = case["input_dir"] / "daily-demo-cases-test-01-23-2020.txt"
    counts = np.loadtxt(latest)
    counts[-1] += 100
    np.savetxt(latest, counts, fmt="%d")
    second = run()
    assert first.archiveDir != second.archiveDir and first.forecastDirs != second.forecastDirs
    for result in (first, second):
        metadata = manifest(result.archiveDir)
        assert metadata["scored"] and len(metadata["forecasts"]) == 1
        path = case["output_dir"] / metadata["forecasts"][0]
        assert manifest(path)["scored"] and path == Path(result.forecastDirs[0])
    assert Path(first.scoresFile).read_bytes() == original != Path(second.scoresFile).read_bytes()
