"""m13. Diagnostic readers must agree with the committed fit, even on a subset."""

from pathlib import Path

import numpy as np
import pytest

import subepipredict as sp


@pytest.fixture
def run(tmp_path):
    data = tmp_path / "daily-demo-cases-test-01-20-2020.txt"
    np.savetxt(data, [2, 3, 3, 5, 8, 10, 12, 15, 19, 24, 22, 20, 18, 16, 12, 8, 5, 3, 3, 2])
    opts = sp.options().replace(
        cumulative1=0, outbreakx=1, caddisease="demo", datatype="cases", cadregion="test",
        DT=1, datevecfirst1=[2020, 1, 1], datevecend1=[2020, 1, 20], caddate1="01-20-2020",
        smoothfactor1=1, calibrationperiod1=20, method1=0, dist1=0, flag1=sp.GGM,
        npatches_fixed=2, onset_fixed=1, topmodelsx=2, numstartpoints=1, B=2,
    )
    kw = dict(input_dir=tmp_path, output_dir=tmp_path / "output", plot=False, verbose=False)
    # Fixed growth rates and exponents avoid dependence on a local solver.
    settings = dict(rLB=2, rUB=2, pLB=0, pUB=0, useParallel=False, rngSeed=1)

    def fit(top):
        return sp.Run_Fit_subepidemicFramework(
            options=opts.replace(topmodelsx=top), fit_settings=settings, **kw
        )[0]

    fit(2)
    names = sp.OutputNames(opts, 1, opts.caddate1, kw["output_dir"])
    return fit, names, opts, kw, data


def test_display_only_bootstrapped_ranks_from_current_run(run):
    fit, names, opts, kw, _ = run
    old = Path(names.ranked_mat(2))
    current = fit(1)
    assert old.exists() and sp.load_mat(old).fitRunId != current.ranked[0].fitRunId
    with pytest.warns(sp.SubEpiPredictWarning, match="TopModelsCapped"):
        assert sp.subepidemicAvailableTopModels([1, 2], names, input_dir=kw["input_dir"]) == [1]
    for read in (sp.plotFit_subepidemicFramework, sp.plotReproductionNumber):
        with pytest.warns(sp.SubEpiPredictWarning, match="TopModelsCapped"):
            assert len(read(options=opts, **kw)) == 1
    # Rankings show the whole verified screen, including unbootstrapped candidates.
    ranks = sp.plotRankings_subepidemicFramework(options=opts, **kw)
    np.testing.assert_allclose(ranks[:, 1], current.RMSES[:2, 2])


@pytest.mark.parametrize("damage", ["missing_marker", "missing_rank", "old_rank", "old_screen", "history", "revision"])
def test_reject_partial_or_mixed_runs_before_reporting(run, damage):
    fit, names, opts, kw, data = run
    marker, = kw["output_dir"].glob("complete-*.mat")
    second = Path(names.ranked_mat(2))
    screen = Path(names.abc_mat())
    if damage == "missing_marker":
        marker.unlink()
    elif damage == "missing_rank":
        second.unlink()
    elif damage in ("old_rank", "old_screen"):
        target = second if damage == "old_rank" else screen
        old = target.read_bytes()
        fit(2)
        target.write_bytes(old)
    elif damage == "history":
        np.savetxt(data, np.loadtxt(data)[::-1])
    else:
        record = sp.load_mat(marker)
        record.fitSignatureJSON = '{"fitRevision":"old","settings":{}}'
        sp.save_mat(marker, record)

    # Even a request for just rank 1 must detect a broken rank 2.
    for read in (sp.plotFit_subepidemicFramework, sp.plotReproductionNumber,
                 sp.plotRankings_subepidemicFramework, sp.plotForecast_subepidemicFramework):
        with pytest.raises(sp.SubEpiPredictError, match="IncompleteFit"):
            read(options=opts.replace(topmodelsx=1), **kw)
    with pytest.raises(sp.SubEpiPredictError, match="IncompleteFit"):
        sp.plotThresholdSensitivity(screen, input_dir=kw["input_dir"])
    assert not list(kw["output_dir"].glob("param-*.csv"))
    assert not list(kw["output_dir"].glob("Rt-*.csv"))


def test_valid_profile_and_replaced_csv(run):
    _, names, _, kw, data = run
    path = Path(names.abc_mat())
    archived, = kw["output_dir"].glob("runs/*/fit/" + path.name)
    assert sp.plotThresholdSensitivity(archived, input_dir=kw["input_dir"]) is None
    with pytest.raises(sp.SubEpiPredictError, match="Missing calibration snapshot.*input_dir"):
        sp.plotThresholdSensitivity(archived, input_dir=data.parent / "missing")
    csv = path.with_name(path.stem + "-refinementProfile.csv")
    for file in (path, csv):
        assert sp.plotThresholdSensitivity(file, input_dir=kw["input_dir"]) is None
    with csv.open("a") as out:
        out.write("2,0,0,0,11,0,1,2,1\n")
    with pytest.raises(sp.SubEpiPredictError, match="IncompleteFit"):
        sp.plotThresholdSensitivity(csv, input_dir=kw["input_dir"])
