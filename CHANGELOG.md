# Changelog

One version number covers the MATLAB toolbox and the Python port. It is recorded in [`CITATION.cff`](CITATION.cff), `python/pyproject.toml` and `subepipredict.__version__`, and each version has a Git tag of the same name with a leading `v` (for example `v2.1.0`).

The **fit revision** (`fitRevision` in `subepidemicFitSignature.m`, `FIT_REVISION` in the Python port) changes whenever the numbers of a fit can change. Every change of fit revision gets a new version, so a version identifies the numbers it produces.

## 2.1.0 — 2026-12-10 (fit revision m5)

Changes to fitted numbers since 2.0.1 (fit revision m1):

- **m2** (2026-11-28). The bounds of `r` depend on the growth model. Logistic, Richards and Gompertz fits change; GGM, GLM and GRM fits (`flag1` 0, 1, 2) do not. `U.rBoundsByKernel = false` reproduces the earlier fits.
- **m3** (2026-12-05). AICc uses the complete likelihood of the calibration points after the first one, and counts the residual variance of least squares. The fitted parameters of a candidate do not change. Its AICc does, and with it the ranking of close candidates and the ensemble weights.
- **m4** (2026-12-05). The generalized Richards model (`flag1 = 2`) is `r C^p (1 - (C/K)^a)`, with the exponent on `C/K`. Fits with `flag1 = 2` change; all others do not.
- **m5** (2026-12-09). Negative-binomial fits and bootstrap refits use the conditional likelihood, and the AICc penalty does not count a parameter whose lower and upper bounds are equal. The quick-start AICc of ranked model 1 is 892.135 (892.158 under m3).

Other changes:

- `make_readme_figures.m` (MATLAB) refits the quick start and exports the six README figures with their settings file.
- The MATLAB and Python reference figures were made again with fit revision m5.
- The Python package takes the toolbox version (it was 1.0.0).

## 2.0.1 — 2026-11-26 (fit revision m1)

Tag `2.0.1`. Fits carry a signature (fit revision and settings), added on 2026-11-18.

## 2.0.0 — 2026-11-26

Tag `v2.0.0`.
