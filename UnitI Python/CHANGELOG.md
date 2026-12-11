# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [0.4.1] - 2026-12-11

### Added
- Documentation site (MkDocs Material): https://yamenetoo.github.io/Statistical-Repository/
### Changed
- PyPI summary updated to describe all seven transformations.

## [0.4.0] - 2026-12-11

### Added
- Seven transformations from the R package UnitTrans: `unit`, `rational`,
  `exponential`, `logit`, `tanh`, `probit`, `cloglog` (`transform=` argument).
- Registry API: `trans_list`, `get_transformation`, `register_transformation`,
  `forward_transformation`, `inverse_transformation`, `check_domain`,
  `detect_transformations`.
- `fit_all` and `best_model`; `auto_select_distribution` gained `transforms=`
  and `include_slow=` (very slow families such as `studentized_range` and
  `ncf` are skipped by default).
- `transform=` and `floc=` in `map_estimate` / `metropolis_hastings`;
  transform propagation in `bootstrap_ci`, `profile_likelihood_ci`, `fit_moments`.
- Demo script `examples/make_demo.py`; README rewritten.

### Fixed
- Frozen distributions keep their attributes.

## [0.3.1] - 2026-12-11

### Changed
- Maximum-likelihood fitting now fixes the base location at 0 by default
  (`floc=0`), since the unit transform assumes `X > 0`. A freely estimated
  location could be negative and push the support of `Y` outside (0, 1).
  Pass `floc=None` to restore the old behaviour.

### Fixed
- `LICENSE` file was empty; it now holds the full MIT licence text.
- Project URLs pointed to a repository and a Read the Docs site that did not
  exist; they now point to the package folder in
  `github.com/yamenetoo/Statistical-Repository` (`UnitI Python/`).
- Build requirement raised to `setuptools>=77`, which the SPDX
  `license = "MIT"` field needs.
- Minimum Python is now 3.10 (3.9 reached end of life in October 2025);
  CI tests 3.10-3.13.

### Added
- CI and publishing workflows moved to the repository root, where GitHub runs
  them (the old `ci.yml` inside the package folder never ran). Publishing to
  PyPI runs when a `unit_transform_dist-v*` tag is pushed (trusted publishing).
- Tests for the default location constraint (`tests/test_fit_loc.py`).

## [0.3.0] - 2026-08-04

### Added
- `lmoments.py`: sample L-moments, L-moment ratios, and L-moment matching
  estimation (`fit_lmoments`) for arbitrary base distributions.
- `regression.py`: `UnitTransformRegression`, a beta-regression-style model
  linking the scale parameter to a linear predictor via a log or identity link.
- `mixture.py`: `UnitTransformMixture`, finite mixtures fit via EM, with
  `pdf`, `cdf`, `rvs`, `aic`, `bic`.
- `bayes.py`: `map_estimate`, `metropolis_hastings`, `posterior_summary`,
  and `PriorSpec` for dependency-free Bayesian estimation.
- `censored.py`: `fit_censored` for right-, left-, and interval-censored
  data, and for truncated observation windows.
- `diagnostics.py`: Pearson, Cox-Snell, and randomised quantile residuals,
  plus an approximate `cooks_distance` case-deletion influence measure.
- `model_selection.py`: `auto_select_distribution` to rank all candidate
  base distributions by AIC/BIC/log-likelihood.
- `py.typed` marker for type-checker support.
- Restructured to a `src/` layout with a corrected `pyproject.toml`
  (`[tool.setuptools.packages.find]`), fixing a package-discovery failure
  that made `pip install -e .` fail entirely on the previous layout.
- Expanded CI matrix (Linux/macOS/Windows, Python 3.9-3.12) plus a build
  and `twine check` job.

### Fixed
- `np.trapz` (removed in NumPy 2.0) replaced with `np.trapezoid` in tests.
- `extras.summary()` previously logged via `logger.info()` with no handler
  configured, so nothing was printed and `None` was returned, contradicting
  the documented behaviour. It now prints by default and returns the
  formatted report string (`verbose=False` to suppress printing).
- `extras.fit_moments("weibull_min", ...)` called `scipy.stats.gamma(...)`
  (a *distribution* object) instead of the gamma *function*; now uses
  `scipy.special.gamma`.
- `extras.profile_likelihood_ci` referenced `scipy.optimize.brentq` without
  importing the `scipy` top-level namespace (`NameError` on any call that
  reached that branch); `brentq` is now imported directly.
- **`extras.profile_likelihood_ci` produced statistically invalid confidence
  intervals** due to two compounding bugs:
  1. `chdtri(1 - alpha, 1)` passed arguments in the wrong order (the
     correct signature is `chdtri(df, probability)`), collapsing the
     chi-square threshold to ~0.
  2. Nuisance parameters (loc, scale) were fixed at their unconstrained MLE
     values for every candidate value of the parameter of interest instead
     of being re-optimised (true profile likelihood requires maximising
     over nuisance parameters at each point). Together these caused the
     reported 95% CI to collapse to a single point at the MLE and to
     frequently exclude the true parameter value. Both are fixed; CIs are
     now noticeably slower to compute (nested optimisation) but correct.
- `UnitTransformMixture`'s weighted component refit allowed an unbounded
  `loc`, occasionally producing simulated values outside (0,1) from `rvs()`;
  `loc` is now bounded to keep the transformed support non-negative, with a
  defensive clip as a second safety net.

## [0.2.0] - earlier internal version
- Initial `UnitTransformDist` core, registry of 50+ base distributions,
  MLE fitting, AIC/BIC, KS/CvM/AD goodness-of-fit tests, hazard functions,
  bootstrap confidence intervals, method-of-moments, and plotting utilities.
