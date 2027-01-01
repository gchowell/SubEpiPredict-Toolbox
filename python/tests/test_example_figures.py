"""Check the reference export using real U.S. snapshots with fixed growth parameters."""

import csv
import json
from pathlib import Path

import pytest

import subepipredict as sp
from subepipredict import make_readme_figures as figures


@pytest.mark.slow
def test_figure_archive_and_scored_weights(tmp_path, monkeypatch, input_dir):
    # Keep the production data, holdout checks and reporting path. Only the
    # growth model and solver budget are simplified to keep this fast in CI.
    opts, forecast, settings = sp.example_settings()
    opts = opts.replace(method1=0, dist1=0, B=3, flag1=sp.GGM, numstartpoints=1)
    settings.update(rLB=700, rUB=700, pLB=0, pUB=0, enhancedStarts=1, refineMaxRounds=1)
    monkeypatch.setattr(sp, "example_settings", lambda parallel=False: (opts, forecast, settings))
    monkeypatch.chdir(tmp_path)
    args = ["--dpi", "45"]
    assert figures.main(args) == 0
    root = Path("output-reference")
    images = root / "images"
    assert {p.name for p in images.glob("*.png")} == {
        "model_fit.png", "parameters.png", "ranking_profiles.png", "rankings.png",
        "ranked_forecasts.png", "ensembles.png", "threshold-sensitivity.png", "forecast_comparison.png",
    }
    assert (images / "forecast_comparison.pdf").read_bytes().startswith(b"%PDF")
    metadata = json.loads((images / "README_figures_info.json").read_text())
    assert len(metadata["forecastArchives"]) == 5
    assert metadata["verification"]["stage"] == 2
    assert metadata["verification"]["stable"] == metadata["verificationStable"]
    for path in metadata["forecastArchives"]:
        manifest = json.loads((root / path / "manifest.json").read_text())
        assert manifest["fitRunId"] == metadata["fitRunId"] and manifest["scored"]
    with (images / "ensemble_scores_4day.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 12
    assert {int(row["WeightCode"]) for row in rows} == {-1, 1, 2, 3}
    assert {int(row["Members"]) for row in rows} == {2, 3, 4}
    assert all(row["Status"] == "Scored" and float(row["WIS"]) > 0 for row in rows)

    def unexpected_refit(*args, **kwargs):
        pytest.fail("An unchanged verified fit should be reused.")

    monkeypatch.setattr(sp, "Run_Fit_subepidemicFramework", unexpected_refit)
    figures.quickstart_fit(root)
