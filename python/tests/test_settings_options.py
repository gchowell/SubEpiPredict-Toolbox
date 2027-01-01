"""Fit settings, option objects, the checks made before a fit, the fitted series, the seed."""

import os

import numpy as np
import pytest
from conftest import identifier_of

import subepipredict as sp
from subepipredict import SubEpiPredictError, SubEpiPredictWarning

# ---- fit settings -------------------------------------------------------------


def test_default_fit_settings():
    S = sp.subepidemicFitSettings()
    assert S.logScaleR and S.logScaleK and S.logScaleAlpha and S.countLikelihoodOnRawData
    assert S.rUpperBoundFactor == 10 and S.fitMaxAttempts == 3 and S.useParallel is False
    assert S.polish and S.polishGradientTol == 10 and S.polishBudget == 100 and S.agreementTol == 1e-2
    assert S.continuationStart and S.bootstrapStarts == 1 and S.rngSeed == 1
    assert S.maxSkippedRefitFraction == 0.05 and S.baselineWindow is None and S.PIIscale is None
    assert S.evidenceRatioLimit == 100 and S.firstThresholdStartFactor == 3 and S.notIdentifiedRatio == 0.5
    assert S.rLB is None and S.KUB is None and dict(S.optimOptions) == {}
    # the shipped options_fit_settings changes nothing
    assert sp.subepidemicFitSettings(sp.options_fit_settings) == S


def test_overrides_from_a_dict_or_a_function():
    S = sp.subepidemicFitSettings(dict(bootstrapStarts=3, rngSeed=None, KUB=5e6, useParallel=1))
    assert S.bootstrapStarts == 3 and S.rngSeed is None and S.KUB == 5e6 and S.useParallel is True
    S = sp.subepidemicFitSettings(lambda: {"polish": False})
    assert S.polish is False
    # a settings struct is passed through unchanged
    assert sp.subepidemicFitSettings(S).polish is False


@pytest.mark.parametrize(
    "override",
    [dict(legacyBounds=2), dict(polishTol=1), dict(polish=3), dict(agreementTol=0), dict(rUpperBoundFactor=-1), dict(fitMaxAttempts=0),
     dict(bootstrapStarts=1.5), dict(rLB=[1, np.nan]), dict(rngSeed=-3), dict(rngSeed=2.5), dict(baselineWindow=0),
     dict(maxSkippedRefitFraction=2), dict(firstThresholdStartFactor=0.5), dict(notIdentifiedRatio=0),
     dict(evidenceRatioLimit=1), dict(PIIscale=[1, 0, 1]), dict(PIIscale=[1, 0, 2, 0, 1, 1]), dict(optimOptions=3)],
)
def test_invalid_fit_settings_are_refused(override):
    with pytest.raises(SubEpiPredictError) as e:
        sp.subepidemicFitSettings(override)
    assert identifier_of(e) == "SubEpiPredict:FitSettings"


def test_fit_signature_ignores_report_only_settings():
    base = sp.subepidemicFitSignature()
    assert base.fitRevision == "m13" and "PIIscale" not in base.settings and "rngSeed" in base.settings
    same, differences = sp.subepidemicFitSignature(base, compare=True)
    assert same and differences == []
    assert base.settings.legacyBounds is False
    same, differences = sp.subepidemicFitSignature(base, settings=dict(legacyBounds=True), compare=True)
    assert not same and differences == ["legacyBounds"]
    same, _ = sp.subepidemicFitSignature(base, settings=dict(evidenceRatioLimit=1000, baselineWindow=14), compare=True)
    assert same
    same, differences = sp.subepidemicFitSignature(base, settings=dict(bootstrapStarts=3, KUB=5e6), compare=True)
    assert not same and differences == ["KUB", "bootstrapStarts"]
    same, differences = sp.subepidemicFitSignature(None, compare=True)
    assert not same and "no signature" in differences[0]
    old = sp.Struct(fitRevision="m9", settings=base.settings)
    same, differences = sp.subepidemicFitSignature(old, compare=True)
    assert not same and differences[0].startswith("fit revision")


def test_fit_signature_survives_storage_as_text():
    from subepipredict.io import from_json, to_json

    signature = sp.subepidemicFitSignature(settings=dict(KUB=[2e6, 5e6], optimOptions={"FunctionTolerance": 1e-8}))
    back = from_json(to_json(signature))
    same, differences = sp.subepidemicFitSignature(
        back, settings=dict(KUB=[2e6, 5e6], optimOptions={"FunctionTolerance": 1e-8}), compare=True
    )
    assert same, differences


def test_seed_makes_the_stream_repeat():
    info = sp.subepidemicSeed("test", verbose=False)
    a = sp.get_rng().random(3)
    assert info.seed == 1 and info.state is not None
    sp.subepidemicSeed("test", verbose=False)
    assert np.array_equal(sp.get_rng().random(3), a)
    # no seed: the stream is left alone
    info = sp.subepidemicSeed("test", dict(rngSeed=None), verbose=False)
    assert info.seed is None and not np.array_equal(sp.get_rng().random(3), a)


# ---- options ------------------------------------------------------------------


def test_quick_start_options():
    o = sp.options()
    assert (o.cumulative1, o.outbreakx, o.caddate1, o.cadregion, o.caddisease, o.datatype) == (
        1, 52, "05-11-2020", "USA", "coronavirus", "deaths")  # fmt: skip
    assert (o.DT, o.datevecfirst1, o.datevecend1) == (1, [2020, 2, 27], [2022, 5, 9])
    assert (o.smoothfactor1, o.calibrationperiod1, o.method1, o.dist1) == (7, 90, 3, 3)
    assert (o.numstartpoints, o.B, o.npatches_fixed, o.topmodelsx, o.flag1, o.onset_fixed) == (20, 40, 2, 4, 1, 0)
    f = sp.options_forecast()
    assert (f.getperformance, f.deletetempfiles, f.forecastingperiod, f.weight_type1) == (1, 1, 4, -1)
    r = sp.options_Rt()
    assert (r.type_GId1, r.mean_GI1, r.var_GI1, r.minGIcoverage) == (1, 11.7, 3.7, 0.99)


def test_rules_of_options_m():
    o = sp.options()
    assert o.replace(method1=4).dist1 == 4 and o.replace(method1=1).dist1 == 1 and o.replace(method1=5).dist1 == 5
    assert o.replace(method1=0, dist1=2).dist1 == 2  # not set automatically for method 0
    assert o.replace(method1=6, dist1=6).dist1 == 6
    assert o.replace(npatches_fixed=1).topmodelsx == 1
    assert o.replace(onset_fixed=1).topmodelsx == 2 and o.replace(onset_fixed=1, npatches_fixed=6).topmodelsx == 4
    assert sp.options_wastewater().caddisease == "Wasterwater_viral_activity_level"
    assert sp.options_measles_SC().onset_fixed == 1 and sp.options_forecast_covid().forecastingperiod == 30


EXAMPLES = ["options", "options_covid", "options_tutorial", "options_SARSsingapore2003", "options_ebolaCongo1995",
            "options_ebolaUganda2022", "options_videoYoutube_Faded", "options_videoYoutube_Uptown_Funk", "options_mpx",
            "options_measles_SC", "options_acutelunginjury", "options_covid_wastewater", "options_wastewater",
            "options_copd", "options_diabetes", "options_yearly"]  # fmt: skip


@pytest.mark.parametrize("name", EXAMPLES)
def test_every_example_passes_the_checks_and_finds_its_data(name, input_dir):
    o = getattr(sp, name)()
    sp.subepidemicCheckSettings(o)
    from subepipredict.io import check_snapshot
    from subepipredict.utils import data_file_name, datenum, load_matrix

    filename = data_file_name(o.cumulative1, o.cadtemporal, o.caddisease, o.datatype, o.cadregion, o.caddate1)
    path = os.path.join(input_dir, filename)
    assert os.path.isfile(path), filename
    data = load_matrix(path)  # every bundled file is a header-free numeric matrix
    assert data.shape[1] >= o.outbreakx and data.shape[0] >= 10
    # The forecast driver stops with SubEpiPredict:SnapshotDateMismatch unless the
    # number of rows is the one the file stamp and the first date imply.
    check_snapshot(o.datevecfirst1, datenum(o.caddate1), o.DT, data.shape[0])

    # The largest candidate has to be rankable after conditioning on the first
    # observation and removing leading zeros. A ten-row window can pass the
    # general settings check yet give infinite AICc for every delayed GLM pair.
    series = data[:, o.outbreakx - 1]
    if o.cumulative1:
        series = np.diff(series, prepend=0.0)
    window = series[-o.calibrationperiod1:]
    usable = len(window) - np.flatnonzero(window > 0)[0]
    criterion = sp.getAICc(o.method1, o.dist1, o.npatches_fixed, o.flag1, 1, 1., usable, o.onset_fixed)
    assert np.isfinite(criterion[0]), name


@pytest.mark.parametrize("name, rows", [
    ("options_mpx", 28), ("options_yearly", 28), ("options_measles_SC", 21), ("options_covid_wastewater", 49)
])
def test_expanded_calibration_windows(name, rows):
    assert getattr(sp, name)().calibrationperiod1 == rows


def test_a_file_with_a_date_column_is_refused(tmp_path):
    from subepipredict.utils import load_matrix

    path = tmp_path / "weekly-flu-cases-X-01-08-2022.txt"
    path.write_text("01/01/2022\t3\n01/08/2022\t5\n")
    with pytest.raises(SubEpiPredictError) as e:
        load_matrix(str(path))
    assert identifier_of(e) == "SubEpiPredict:DataFileNotNumeric" and path.name in e.value.message


def test_check_settings_lists_every_problem():
    bad = sp.options().as_dict()
    bad.update(method1=0, dist1=3, flag1=[1, 1], B=0, DT=2)
    with pytest.raises(SubEpiPredictError) as e:
        sp.subepidemicCheckSettings(bad)
    message = e.value.message
    assert identifier_of(e) == "SubEpiPredict:InvalidSettings" and "(4 problems)" in message
    assert "method1 = 0 with dist1 = 3 cannot run" in message and "flag1" in message and "B = 0" in message
    assert "DT = 2" in message


@pytest.mark.parametrize(
    "change, text",
    [(dict(method1=2), "Pearson"), (dict(method1=7), "method1 = 7 is not valid"), (dict(dist1=9), "dist1 = 9"),
     (dict(method1=1, dist1=3), "needs dist1 = 1"), (dict(method1=4, dist1=3), "needs dist1 = 4"),
     (dict(method1=6, dist1=0), "Laplace"), (dict(npatches_fixed=0), "npatches_fixed"), (dict(onset_fixed=2), "onset_fixed"),
     (dict(smoothfactor1=0), "smoothfactor1"), (dict(calibrationperiod1=1), "calibrationperiod1"),
     (dict(numstartpoints=0), "numstartpoints"), (dict(topmodelsx=0), "topmodelsx"), (dict(cumulative1=2), "cumulative1"),
     (dict(outbreakx=[1, 0]), "outbreakx")],
)
def test_check_settings_single_problems(change, text):
    S = sp.options().as_dict()
    S.update(change)
    with pytest.raises(SubEpiPredictError) as e:
        sp.subepidemicCheckSettings(S)
    assert text in e.value.message and e.value.message.startswith("The settings cannot run. ")


def test_check_settings_accepts_valid_combinations_and_reports_missing_fields():
    S = sp.options().as_dict()
    for method1, dist1 in ((0, 0), (0, 1), (0, 2), (1, 1), (3, 3), (4, 4), (5, 5), (6, 6), (6, 1)):
        S.update(method1=method1, dist1=dist1)
        sp.subepidemicCheckSettings(S)
    del S["B"]
    with pytest.raises(SubEpiPredictError) as e:
        sp.subepidemicCheckSettings(S)
    assert "B is missing." in e.value.message


# ---- fitted series ------------------------------------------------------------

SERIES = np.array([1.0, 0, 3, 5, 9, 14, 12, 20, 18, 11])


def test_count_likelihoods_are_fitted_to_the_raw_counts():
    for method1 in (1, 3, 4, 5):
        y, info = sp.subepidemicFitSeries(SERIES, 7, method1)
        assert np.array_equal(y, SERIES) and info.usedRawData and info.smoothingSpan == 1
    y, info = sp.subepidemicFitSeries(SERIES, 7, 3, dict(countLikelihoodOnRawData=False))
    assert info.smoothedCountLikelihood and np.allclose(y, sp.movmean(SERIES, 7))


def test_least_squares_is_fitted_to_the_moving_average():
    for method1 in (0, 6):
        y, info = sp.subepidemicFitSeries(SERIES, 3, method1)
        assert np.allclose(y, sp.movmean(SERIES, 3)) and info.smoothingSpan == 3 and not info.usedRawData
    y, info = sp.subepidemicFitSeries(SERIES, 1, 0)
    assert np.array_equal(y, SERIES) and info.usedRawData


def test_fit_series_errors_and_warning():
    negative = SERIES.copy()
    negative[3] = -2
    with pytest.raises(SubEpiPredictError) as e:
        sp.subepidemicFitSeries(negative, 7, 3)
    assert identifier_of(e) == "SubEpiPredict:NegativeCounts"
    assert sp.subepidemicFitSeries(negative, 1, 0)[0][3] == -2  # least squares accepts it
    with pytest.warns(SubEpiPredictWarning, match="NonIntegerCounts"):
        _, info = sp.subepidemicFitSeries(SERIES + 0.5, 7, 1)
    assert info.nNonInteger == SERIES.size
    for args, identifier in (
        (([], 7, 3), "SubEpiPredict:InvalidData"),
        ((SERIES, 7, 9), "SubEpiPredict:InvalidMethod"),
        ((SERIES, 0.5, 3), "SubEpiPredict:InvalidSmoothing"),
    ):
        with pytest.raises(SubEpiPredictError) as e:
            sp.subepidemicFitSeries(*args)
        assert identifier_of(e) == identifier


# ---- warnings -----------------------------------------------------------------


def test_warning_log_counts_kinds_and_prints_a_summary(capsys):
    sp.subepidemicWarningLog("start")
    with pytest.warns(SubEpiPredictWarning) as record:
        sp.subepidemicWarning("SubEpiPredict:TestA", "first %d", 1)
        sp.subepidemicWarning("SubEpiPredict:TestA", "second %d", 2)
        sp.subepidemicWarning("SubEpiPredict:TestB", "other")
    assert record[0].message.identifier == "SubEpiPredict:TestA"
    log = sp.subepidemicWarningLog("get")
    assert [(e["id"], e["count"], e["message"]) for e in log] == [
        ("SubEpiPredict:TestA", 2, "first 1"), ("SubEpiPredict:TestB", 1, "other")]  # fmt: skip
    sp.subepidemicWarningLog("summary", "my run")
    out = capsys.readouterr().out
    assert "my run finished with 2 kind(s) of warning" in out and "(2 times; first:) first 1" in out
    sp.subepidemicWarningLog("start")
    assert sp.subepidemicWarningLog("get") == []
    with pytest.raises(SubEpiPredictError):
        sp.subepidemicWarningLog("nothing")


def test_empirical_dispersion_by_rank():
    from subepipredict.noise import _bootstrap_dispersion

    settings = sp.subepidemicFitSettings
    assert settings({}).dispersionMethod == "pearson"
    assert settings(dict(dispersionMethod="legacy")).dispersionMethod == "legacy"
    with pytest.raises(SubEpiPredictError, match="dispersionMethod"):
        settings(dict(dispersionMethod="typo"))
    y, mu = [8, 1, 4, 8, 10], [8, .1, 1, 4, 10]
    first = _bootstrap_dispersion(y, mu, 1, "pearson")
    assert first.nUsed == 3 and first.dof == 2 and first.excludedSmallMean == 1
    assert first.phi == first.factor1 == 6.5 and not first.poissonFallback
    second = _bootstrap_dispersion(y, y, 1, "pearson")
    assert second.poissonFallback and second.factor1 == 1 and second.phi == 0
    short = _bootstrap_dispersion(y, mu, 3, "pearson")
    assert short.poissonFallback and short.factor1 == 1 and np.isnan(short.phi)
    legacy = _bootstrap_dispersion(np.arange(1, 9), np.arange(1, 9), 0, "legacy")
    assert legacy.factor1 == pytest.approx(7 / 6)


@pytest.mark.parametrize("name", EXAMPLES)
def test_example_settings_pair_with_bundled_snapshots(name, input_dir):
    from subepipredict.io import getData, load_area_series
    from subepipredict.utils import data_file_name, datenum, datevec

    o, f, overrides = sp.example_settings(getattr(sp, name))
    settings = sp.subepidemicFitSettings(overrides)
    assert settings.rngSeed == 1 and settings.adaptiveMultiStart and not settings.useParallel
    assert settings.plotThresholdSensitivity == settings.adaptiveThreshold == (o.onset_fixed == 0)
    assert (o.dist1 == 2) == (name == "options_covid")
    assert o.topmodelsx >= 2
    assert settings.dispersionMethod == "pearson"
    rule = {"options_covid": 1, "options_mpx": "inverse_calibration_wis",
            "options_covid_wastewater": "softmax_calibration_wis"}.get(name, -1)
    assert f.weight_type1 == rule
    assert f.forecastingperiod == (30 if name in ("options_covid", "options_ebolaUganda2022") else 4)
    assert f.getperformance == (name in ("options", "options_covid", "options_tutorial", "options_mpx",
                                         "options_yearly", "options_covid_wastewater"))
    if not f.getperformance:
        assert o.datevecend1 == datevec(datenum(o.caddate1))
        return
    filename = data_file_name(o.cumulative1, o.cadtemporal, o.caddisease, o.datatype, o.cadregion, o.caddate1)
    series, _ = load_area_series(filename, o.outbreakx, o.cumulative1, input_dir)
    # Annual getData takes the origin. Daily and weekly getData take the first target.
    first = datevec(datenum(o.caddate1) if o.DT == 365 else datenum(o.datevecfirst1) + len(series)*o.DT)
    truth = getData(o.cumulative1, o.cadtemporal, o.caddisease, o.datatype, o.cadregion, o.DT,
                    o.datevecfirst1, o.datevecend1, first, o.outbreakx, f.forecastingperiod, input_dir)
    assert len(truth) == f.forecastingperiod and np.isfinite(truth).all()
