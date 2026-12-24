"""Trace selection, rendering and automatic companion export, fit revision m7."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.io import savemat

import subepipredict as sp
from subepipredict.refinement import PROFILE_COLUMNS
from subepipredict.sensitivity import write_threshold_sensitivity

# Same data as testThresholdSensitivity.m. The component counts share a
# parent and three minima tie. Partial and failed points have low scores.
PROFILE = np.array([
    [3, 8, 0, 8, 11, 6, 1, 3, 0],
    [3, 8, 1, 7, 10, 5, 1, 3, 1],
    [2, 12, 0, 12, 10, 9, 1, 2, 1],
    [2, 8, 0, 8, 13, 6, 1, 2, 0],
    [2, 8, 1, 7, 10, 5, 1, 2, 1],
    [2, 8, 1, 9, 12, 4, 1, 2, 0],
    [2, 8, 2, 6, 3, 1, 0, 2, 0],
    [2, 8, 2, 5, 2, 1, 1, 1, 0],
    [2, 8, 3, 4, np.nan, np.nan, 1, 2, 0],
    [2, 0, 0, 0, 17, 0, 1, 2, 1],
])


def _points(ax):
    return {line.get_label(): line for line in ax.lines if not line.get_label().startswith("_")}


def test_selection_and_delta_are_local(tmp_path):
    before = PROFILE.copy()
    fig = sp.plotThresholdSensitivity(PROFILE)
    assert len(fig.axes) == 2
    assert fig.axes[0].get_ylim() == fig.axes[1].get_ylim()
    for ax, x in zip(fig.axes, [[8, 7, 9], [6, 5, 4]]):
        pts = _points(ax)
        np.testing.assert_equal(pts["Evaluated fit"].get_xdata(), x)
        np.testing.assert_equal(pts["Evaluated fit"].get_ydata(), [3, 0, 2])
        np.testing.assert_equal(pts["Coarse parent"].get_xydata(), [[x[0], 3]])
        np.testing.assert_equal(pts["Selected fit"].get_xydata(), [[x[1], 0]])
        np.testing.assert_equal(pts["ΔAICc = 2"].get_ydata(), [2, 2])
        assert len(ax.lines) == 4  # never connect across rejected points
    assert "Second onset" in fig.axes[1].get_xlabel()
    np.testing.assert_equal(PROFILE, before)
    fig.savefig(tmp_path / "panels.png")
    assert (tmp_path / "panels.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_no_line_across_reversed_onsets():
    fig = sp.plotThresholdSensitivity(PROFILE[3:6])
    assert [len(ax.lines) for ax in fig.axes] == [5, 4]


@pytest.mark.parametrize("source", ["matrix", "screen", "mat", "csv"])
def test_formats_and_parent_selector(tmp_path, source):
    data = dict(refinementProfile=PROFILE)
    value = PROFILE
    if source == "mat":
        value = tmp_path / "ABC.mat"
        savemat(value, data)
    elif source == "csv":
        value = tmp_path / "refinementProfile.csv"
        np.savetxt(value, PROFILE, delimiter=",", comments="", header=",".join(PROFILE_COLUMNS))
    elif source == "screen":
        value = sp.Struct(data)
    fig = sp.plotThresholdSensitivity(value, 3, 8 + np.spacing(8))
    assert "Last onset" in fig.axes[1].get_xlabel()
    np.testing.assert_equal(_points(fig.axes[0])["Evaluated fit"].get_xydata(), [[8, 1], [7, 0]])
    same = sp.plotThresholdSensitivity(value, 2, 0)
    for ax in same.axes:
        np.testing.assert_equal(_points(ax)["Selected fit"].get_xydata(), [[0, 0]])
        np.testing.assert_equal(_points(ax)["Coarse parent"].get_xydata(), [[0, 0]])


@pytest.mark.parametrize("n,q", [(1, None), (2.5, None), (2, -1), (2, np.inf), (4, 8), (2, 23)])
def test_unknown_or_invalid_selection(n, q):
    with pytest.raises(ValueError):
        sp.plotThresholdSensitivity(PROFILE, n, q)
    assert not plt.get_fignums()


def test_empty_or_malformed_inputs(tmp_path):
    for obj in [np.empty((0, 9)), {"refinementProfile": []}]:
        assert sp.plotThresholdSensitivity(obj) is None
    csv = tmp_path / "empty.csv"
    csv.write_text(",".join(PROFILE_COLUMNS) + "\n")
    assert sp.plotThresholdSensitivity(csv) is None
    csv.write_text("wrong,columns\n")
    for obj in [csv, {}, np.ones((3, 7)), PROFILE[1:2], PROFILE[[3, 4, 4]]]:
        with pytest.raises(ValueError):
            sp.plotThresholdSensitivity(obj)
    assert not plt.get_fignums()


def _fit(folder, **options):
    y = np.array([1., 2, 2, 2, 3] + [4.] * 11)
    t = np.arange(len(y))
    settings = dict(rLB=2., rUB=2., pLB=0., pUB=0., adaptiveThreshold=True, **options)
    return sp.fittingModifiedLogisticFunctionPatchABC(
        "profile.txt", np.c_[t, y], 1, t + 1, 5, 0, 2, method1=1, dist1=1, npatches_fixed=2,
        onset_fixed=0, smoothfactor1=1, calibrationperiod1=len(y), fit_settings=settings,
        output_dir=folder, plot=False, verbose=False, rng=1,
    )


def test_new_round_limit_and_old_override(tmp_path):
    new = _fit(tmp_path, refineOnsetTol=0, refineAICcTol=0)[-1]
    old = _fit(tmp_path, refineOnsetTol=0, refineAICcTol=0, refineMaxRounds=5)[-1]
    for run, cap in [(new, 10), (old, 5)]:
        assert run.refinementSettings["refineMaxRounds"] == cap
        assert run.refinementSummary[0, 5:].tolist() == [cap, 2]
        assert len(run.refinementProfile) == 1 + cap * 2
    np.testing.assert_equal(new.refinementProfile[:11, :8], old.refinementProfile[:, :8])
    assert not list(tmp_path.glob("*.png"))


def test_auto_export_and_signature(tmp_path):
    setting = dict(plotThresholdSensitivity=True)
    base = sp.subepidemicFitSignature()
    assert "plotThresholdSensitivity" not in base.settings
    assert sp.subepidemicFitSignature(base, settings=setting, compare=True) == (True, [])
    user = plt.figure()
    first = _fit(tmp_path)
    assert first[-1].sensitivityFile is None
    second = _fit(tmp_path, **setting)
    for i in (0, 1, 4):
        np.testing.assert_array_equal(first[i], second[i])
    np.testing.assert_equal(first[-1].refinementProfile, second[-1].refinementProfile)
    png = Path(second[-1].sensitivityFile)
    assert png.name == Path(second[-1].file).stem + "-thresholdSensitivity.png"
    assert png.read_bytes().startswith(b"\x89PNG")
    assert plt.gcf() == user and len(plt.get_fignums()) == 1
    assert _fit(tmp_path)[-1].sensitivityFile is None
    assert not png.exists()
    assert write_threshold_sensitivity(tmp_path / "none", [], True) is None
    assert not list(tmp_path.glob("*.png"))


def test_export_failure_does_not_invalidate_fit(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise OSError("simulated renderer error")
    monkeypatch.setattr("subepipredict.sensitivity._draw", fail)
    with pytest.warns(sp.SubEpiPredictWarning, match="simulated renderer error"):
        result = _fit(tmp_path, plotThresholdSensitivity=True)
    assert Path(result[-1].file).is_file() and result[-1].sensitivityFile is None
    assert len(result[-1].refinementProfile) > 0 and not plt.get_fignums()
