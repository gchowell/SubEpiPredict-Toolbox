"""Verification must come from the same data folder as the fitting snapshot."""
import json
from pathlib import Path

import numpy as np
import pytest

import subepipredict as sp
from subepipredict import utils

TRAIN = "cumulative-daily-coronavirus-deaths-USA-05-11-2020.txt"
LATEST = "cumulative-daily-coronavirus-deaths-USA-05-09-2022.txt"


def _small_run(out, **kw):
    # Constant incidence makes a wrong series immediately apparent.
    opts = sp.options().replace(method1=0, dist1=0, flag1=sp.GGM, npatches_fixed=1,
                                numstartpoints=1, B=3, smoothfactor1=1)
    settings = dict(useParallel=False, rngSeed=1, rLB=2, rUB=2, pLB=0, pUB=0)
    return dict(options=opts, fit_settings=settings, output_dir=out, verbose=False, plot=False, **kw)


def test_example_discovery_requires_no_custom_folder(tmp_path, monkeypatch, input_dir):
    monkeypatch.chdir(tmp_path)
    assert Path(utils.resolve_input_file(TRAIN)).parent == Path(input_dir)
    for folder in ["./input", tmp_path / "absent"]:
        assert utils.find_input_file(TRAIN, folder) is None
        with pytest.raises(FileNotFoundError, match="05-11-2020"):
            utils.resolve_input_file(TRAIN, folder)
    (tmp_path / "input").mkdir()
    assert utils.find_input_file(TRAIN) is None
    assert Path(utils.resolve_input_file(TRAIN, input_dir)).parent == Path(input_dir)


@pytest.mark.parametrize("explicit", [True, False])
def test_colliding_training_name_cannot_borrow_verification(tmp_path, monkeypatch, input_dir, explicit):
    monkeypatch.chdir(tmp_path)
    folder = tmp_path / ("my-data" if explicit else "input")
    folder.mkdir()
    assert (Path(input_dir) / LATEST).is_file()
    calibration = np.tile(2 * np.arange(1, 76)[:, None], (1, 52))
    np.savetxt(folder / TRAIN, calibration, fmt="%d")
    output = tmp_path / "output"
    run = _small_run(output, **({"input_dir": folder} if explicit else {}))
    fit = sp.Run_Fit_subepidemicFramework(**run)[0]
    root = output / "runs" / fit.fitRunId
    with pytest.raises(FileNotFoundError, match="05-09-2022.*getperformance=0") as error:
        sp.plotForecast_subepidemicFramework(**run)
    assert str(folder) in str(error.value)
    assert not list(root.glob("forecast-*"))
    assert not list(output.glob("performance-forecasting-*.csv"))

    # Forecast-only mode remains valid. Nothing is filled from the example.
    future = sp.options_forecast().replace(getperformance=0)
    result = sp.plotForecast_subepidemicFramework(options_forecast=future, **run)
    assert all(a.size == 0 for a in result)
    unscored, = root.glob("forecast-*")
    meta = json.loads((unscored / "manifest.json").read_text())
    assert not meta["scored"] and meta["verificationFile"] is None
    names, rows = sp.readtable(next(unscored.glob("ranked(1)-*.csv")))
    assert np.isnan(rows[-4:, names.index("data")]).all()

    # Once a local snapshot is available, only its targets should be scored.
    targets = np.array([1, 2, 3, 4])
    totals = calibration[-1] + np.cumsum(targets)[:, None]
    np.savetxt(folder / LATEST, np.vstack([calibration, totals]), fmt="%d")
    _, _, baseline, _ = sp.plotForecast_subepidemicFramework(**run)
    assert baseline.flat[0] == pytest.approx(1.0)
    scored, = set(root.glob("forecast-*")) - {unscored}
    meta = json.loads((scored / "manifest.json").read_text())
    assert meta["scored"] and meta["inputSource"] == "local"
    assert meta["calibrationFile"] == TRAIN and meta["verificationFile"] == LATEST
    names, rows = sp.readtable(next(scored.glob("ranked(1)-*.csv")))
    np.testing.assert_array_equal(rows[-4:, names.index("data")], targets)


def test_rolling_does_not_borrow_latest_or_origins(tmp_path, input_dir):
    run = _small_run(tmp_path / "output", input_dir=tmp_path)
    run.pop("verbose")
    with pytest.raises(sp.SubEpiPredictError, match="RollingInput.*05-09-2022"):
        sp.subepidemicRollingForecast(["05-11-2020"], 4, quiet=True, **run)
    assert not (tmp_path / TRAIN).exists()
    latest = np.tile(2 * np.arange(1, 80)[:, None], (1, 52))
    latest[75:] += np.arange(1, 5)[:, None]
    np.savetxt(tmp_path / LATEST, latest, fmt="%d")
    r = sp.subepidemicRollingForecast(["05-11-2020"], 4, quiet=True, **run)
    assert r.status[0, 2] == 1 and r.status[0, 4] == 1, r.notes
    np.testing.assert_array_equal(np.loadtxt(tmp_path / TRAIN), latest[:75])


def test_default_rolling_keeps_examples_read_only(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    example = tmp_path / "bundle"
    example.mkdir()
    monkeypatch.setattr(utils, "_BUNDLED_INPUT_DIRS", (str(example),))
    totals = np.tile(2 * np.arange(1, 80)[:, None], (1, 52))
    totals[75:] += np.arange(1, 5)[:, None]
    np.savetxt(example / LATEST, totals, fmt="%d")
    run = _small_run(tmp_path / "output")
    run.pop("verbose")
    result = sp.subepidemicRollingForecast(["05-11-2020"], 4, quiet=True, **run)
    assert result.status[0, 4] == 1, result.notes
    assert (Path(result.inputDir) / TRAIN).is_file()
    assert json.loads((Path(result.archiveDir) / "manifest.json").read_text())["inputSource"] == "bundled"
    assert not (example / TRAIN).exists() and not (tmp_path / "input").exists()


def test_omitted_folder_after_local_fit_does_not_switch_to_identical_example(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    example = tmp_path / "bundle"
    local = tmp_path / "custom"
    example.mkdir()
    local.mkdir()
    monkeypatch.setattr(utils, "_BUNDLED_INPUT_DIRS", (str(example),))
    totals = np.tile(2 * np.arange(1, 80)[:, None], (1, 52))
    np.savetxt(example / LATEST, totals, fmt="%d")
    for folder in [example, local]:
        np.savetxt(folder / TRAIN, totals[:75], fmt="%d")
    run = _small_run(tmp_path / "output")
    sp.Run_Fit_subepidemicFramework(input_dir=local, **run)
    with pytest.raises(sp.SubEpiPredictError, match="local data.*input_dir"):
        sp.plotForecast_subepidemicFramework(**run)
