# unit_transform_dist

**unit_transform_dist** builds probability distributions on the unit interval (0, 1) by transforming
any baseline distribution from `scipy.stats`: if `X` has a baseline law and `g` maps its support into
(0, 1), then `Y = g(X)` is a new unit-interval distribution with `pdf`, `cdf`, `ppf`, `rvs`, maximum
likelihood fitting and the usual scipy interface.

It is the Python companion of the R package
[UnitTrans](https://cran.r-project.org/package=UnitTrans).

![Seven transformations](assets/demo.png)

| Section | What it covers |
|---|---|
| [Getting started](getting-started.md) | Installation and a five-minute example |
| [Transformations](transformations.md) | The seven maps, domains and known identities |
| [Fitting and model selection](fitting.md) | `fit_unit_transform`, `fit_all`, `best_model`, `auto_select_distribution` |
| [Inference](inference.md) | Bootstrap and profile intervals, MAP, Metropolis–Hastings, censored data, residuals |
| [Regression and mixtures](regression-mixtures.md) | Covariates on the scale, finite mixtures |
| [Your own transformation](custom.md) | `register_transformation` |
| [Theory](theory.md) | Densities, quantiles and the stability tricks used |
| [API reference](api.md) | Every public function |

## Design principles

1. **Verifiable ground truth.** Closed forms (e.g. exponential map of an Exp(3) gives Beta(3,1)) are tested.
2. **Numerically stable.** Log-Jacobians are written with `log1p`, `expm1`, `expit`, `ndtr`.
3. **One scipy-style object.** Frozen distributions, `fit`, `rvs`, `interval`, `moment` all work.
4. **Tested.** More than 120 automated tests on Python 3.10–3.13, Linux, macOS and Windows.
