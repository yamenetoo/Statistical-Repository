<div align="center">

# unit_transform_dist

**Probability distributions on (0, 1) built from any `scipy.stats` baseline through seven monotone transformations: densities, fitting, model selection, regression, mixtures, Bayesian and censored-data inference in Python**

[![Tests](https://github.com/yamenetoo/Statistical-Repository/actions/workflows/unit-transform-dist-ci.yml/badge.svg)](https://github.com/yamenetoo/Statistical-Repository/actions/workflows/unit-transform-dist-ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue.svg)](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/pyproject.toml)
[![PyPI](https://img.shields.io/pypi/v/unit_transform_dist.svg)](https://pypi.org/project/unit_transform_dist/)
[![Version](https://img.shields.io/badge/version-0.4.0-orange.svg)](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/CHANGELOG.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/LICENSE)

[Transformations](#transformations) ·
[Example](#example) ·
[Model selection](#choosing-a-baseline-and-a-transformation) ·
[Tutorial](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/docs/tutorial.rst) ·
[API reference](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/docs/api.rst) ·
[Changelog](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/CHANGELOG.md)

</div>

---

Proportions, rates, indices and probabilities live on the unit interval, and the beta
distribution is rarely flexible enough for them. `unit_transform_dist` builds a new
distribution on (0, 1) for every pair of a baseline law $X$ from `scipy.stats` and a
monotone map $g$, by setting $Y = g(X)$. Each pair is a full `scipy.stats.rv_continuous`
object with exact density, distribution, quantile and random-number functions, so the
whole `scipy` toolbox works on it, and the package adds maximum-likelihood fitting,
automatic selection of the baseline and the transformation, goodness-of-fit tests,
regression, mixtures, Bayesian estimation and censored-data methods.

<p align="center">
  <img src="https://raw.githubusercontent.com/yamenetoo/Statistical-Repository/main/UnitI%20Python/examples/demo.png" alt="Densities of seven unit-interval transformations of a gamma and a normal baseline" width="95%">
</p>

## Features

- **Seven transformations.** `unit` $1/(1+X)$, `rational` $X/(1+X)$, `exponential` $e^{-X}$ and `tanh` $1-\tanh(X/2)$ for baselines on $(0,\infty)$; `logit`, `probit` and `cloglog` for baselines on the whole real line. They are the transformations of the R package [UnitTrans](https://cran.r-project.org/package=UnitTrans), plus the original unit transform of this package. You can register your own with `register_transformation`.
- **Any baseline.** Every continuous `scipy.stats` family: 50+ families on $(0,\infty)$ and, for the real-line maps, also the families on $\mathbb{R}$ (normal, logistic, Gumbel, Student t, skew-normal, ...). `check_domain` and `detect_transformations` say which pairs are valid.
- **Exact and stable.** $f_Y(y) = f_X(g^{-1}(y))\,|dg^{-1}(y)/dy|$ with the log-Jacobian in closed form; tail probabilities come from the baseline's own `cdf`/`sf` and quantiles from its `ppf`/`isf`, never from `1 - p`.
- **Fitting.** Maximum likelihood (`fit_unit_transform`), L-moments, method of moments, and MAP or Metropolis-Hastings estimation. For $(0,\infty)$ maps the baseline location is fixed at 0 so the support of $Y$ stays inside (0, 1).
- **Model selection.** `fit_all`, `best_model` and `auto_select_distribution` fit every (baseline, transformation) pair and rank them by AIC, BIC or log-likelihood, with Kolmogorov-Smirnov p-values.
- **Inference and diagnostics.** Kolmogorov-Smirnov, Cramér-von Mises and Anderson-Darling tests; bootstrap and profile-likelihood confidence intervals; hazard functions; Pearson, Cox-Snell and randomised quantile residuals; Cook's distance.
- **Models for (0, 1) data.** Beta-regression-style `UnitTransformRegression`, finite mixtures fitted by EM (`UnitTransformMixture`), and fitting under right, left and interval censoring or truncation (`fit_censored`).
- **Plots.** PDF, CDF, survival, Q-Q and P-P plots with matplotlib.

## Installation

```bash
pip install unit_transform_dist
pip install "git+https://github.com/yamenetoo/Statistical-Repository.git#subdirectory=UnitI Python"   # development version
```

Requires Python 3.10 or later, NumPy 1.21 or later, SciPy 1.7 or later and matplotlib 3.4 or later.

## Transformations

| name | $Y = g(X)$ | $X = g^{-1}(Y)$ | baseline $X$ on | monotone |
|---|---|---|---|---|
| `unit` (default) | $1/(1+X)$ | $1/Y - 1$ | $[0, \infty)$ | decreasing |
| `rational` | $X/(1+X)$ | $Y/(1-Y)$ | $[0, \infty)$ | increasing |
| `exponential` | $e^{-X}$ | $-\log Y$ | $(0, \infty)$ | decreasing |
| `tanh` | $2/(1+e^{X}) = 1-\tanh(X/2)$ | $\log(2/Y - 1)$ | $(0, \infty)$ | decreasing |
| `logit` | $1/(1+e^{-X})$ | $\log\{Y/(1-Y)\}$ | $\mathbb{R}$ | increasing |
| `probit` | $\Phi(X)$ | $\Phi^{-1}(Y)$ | $\mathbb{R}$ | increasing |
| `cloglog` | $1-\exp(-e^{X})$ | $\log\{-\log(1-Y)\}$ | $\mathbb{R}$ | increasing |

```python
import unit_transform_dist as utd

utd.trans_list()                     # the table above, as a list of dicts
utd.detect_transformations("norm")   # ['logit', 'probit', 'cloglog']
utd.detect_transformations("gamma")  # all seven
```

Some pairs are known laws: an exponential baseline with `exponential` gives a beta law
($X \sim \mathrm{Exp}(\lambda) \Rightarrow e^{-X} \sim \mathrm{Beta}(\lambda, 1)$), a beta-prime
baseline with `rational` gives $\mathrm{Beta}(a, b)$, and `logit` with a normal baseline
is the logit-normal law, which equals `unit` and `rational` with a log-normal baseline.
The test suite checks each of these identities.

## Example

```python
import unit_transform_dist as utd

# Y = exp(-X) with X ~ Gamma(2.5): a scipy.stats distribution on (0, 1)
d = utd.make_unit_transform("gamma", base_shape_params=(2.5,), transform="exponential")
d.pdf(0.3), d.cdf(0.3), d.ppf(0.5)   # (0.994, 0.790, 0.114)
d.mean()                             # 0.177 = 2 ** -2.5
y = d.rvs(size=1000, random_state=1)

# Maximum-likelihood fit of a Weibull baseline under the rational map
f = utd.fit_unit_transform(y, "weibull_min", transform="rational")
f.base_shape_params, f.base_scale

# The default transform is the original Y = 1 / (1 + X)
utd.make_unit_transform("gamma", base_shape_params=(2.5,)).pdf(0.3)   # 2.889
```

### Choosing a baseline and a transformation

```python
truth = utd.make_unit_transform("weibull_min", (1.8,), base_scale=0.7, transform="rational")
y = truth.rvs(size=800, random_state=1)

ranking = utd.fit_all(y, dists=("gamma", "weibull_min", "lognorm", "norm"))
for r in ranking[:3]:
    print(r["transform"], r["name"], round(r["aic"], 1), r["n_params"])
# probit weibull_min -963.8 3
# rational weibull_min -961.6 2
# logit weibull_min -959.6 3

best = utd.best_model(y)        # the top fitted distribution; best.ranking holds the table
utd.auto_select_distribution(y, transforms="all", top_n=5)   # every admissible scipy family
```

`fit_all` and `best_model` try the pairs you list; `auto_select_distribution` tries every
admissible `scipy.stats` family (slow families such as `studentized_range` only with
`include_slow=True`). Pairs a baseline cannot support, such as `norm` with `unit`, are
skipped.

### Inference, regression and other models

```python
from unit_transform_dist import (
    UnitTransformExtras, UnitTransformRegression, UnitTransformMixture,
    fit_censored, map_estimate, metropolis_hastings, posterior_summary,
    quantile_residuals,
)

fitted = utd.fit_unit_transform(y, "gamma", transform="rational")
model = UnitTransformExtras(fitted, y)
model.summary()               # log-likelihood, AIC/BIC, KS, CvM and AD tests
model.bootstrap_ci()          # parameter intervals, refitted under the same transform
quantile_residuals(fitted, y)

map_estimate(y, "gamma", transform="rational")                 # MAP / MLE
posterior_summary(metropolis_hastings(y, "gamma", transform="rational"))

UnitTransformRegression("gamma", link="log").fit(X, y)         # covariates on the scale
UnitTransformMixture(["gamma", "gamma"]).fit(y, random_state=0)
fit_censored(y, "gamma", status=status, upper=upper)           # censored or truncated data
```

Regression, mixtures, censored fitting, L-moments and Cook's distance currently use the
default `unit` transform; MLE, method of moments, bootstrap and profile-likelihood
intervals, MAP and Metropolis-Hastings and model selection accept every transformation.

### Your own transformation

```python
import numpy as np
from unit_transform_dist import Transformation, register_transformation

register_transformation(Transformation(
    "sqexp", "Y = exp(-X^2)", "X = sqrt(-log Y)", domain="nonneg", decreasing=True,
    g=lambda x: np.exp(-x ** 2),
    ginv=lambda y: np.sqrt(-np.log(y)),
    logjac=lambda y: -np.log(2 * y * np.sqrt(-np.log(y))),   # log |d g^{-1}(y) / dy|
))
utd.make_unit_transform("halfnorm", transform="sqexp").pdf(0.5)
```

## Related software

In R, [UnitTrans](https://cran.r-project.org/package=UnitTrans) (M. Y. AL Mohamad and
A. A. Heydari) provides the same transformations with `dtrans`/`ptrans`/`qtrans`/`rtrans`,
fitting and model selection, and [betareg](https://CRAN.R-project.org/package=betareg)
and [gamlss](https://CRAN.R-project.org/package=gamlss) provide regression for (0, 1)
responses. In Python, `scipy.stats` offers the beta family and `statsmodels` offers beta
regression. `unit_transform_dist` turns every `scipy.stats` family into a family on
(0, 1) under seven maps, with fitting and selection across all of them.

## Citation

If you use `unit_transform_dist` in published work, please cite it:

```bibtex
@software{almohamad_unit_transform_dist,
  author  = {AL-Mohamad, M. Yamen and Heydari, Ali Akbar and Jabbari Khamnei, Hossein},
  title   = {unit\_transform\_dist: Probability distributions on (0,1) from transformed baselines},
  year    = {2026},
  version = {0.4.0},
  url     = {https://github.com/yamenetoo/Statistical-Repository/tree/main/UnitI%20Python}
}
```

## Contributing

Bug reports and pull requests are welcome; see
[CONTRIBUTING.md](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/CONTRIBUTING.md).
Please open an [issue](https://github.com/yamenetoo/Statistical-Repository/issues) to
discuss larger changes first.

## License

`unit_transform_dist` is released under the
[MIT License](https://github.com/yamenetoo/Statistical-Repository/blob/main/UnitI%20Python/LICENSE).

Developed by M. Yamen AL-Mohamad ([ORCID 0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203)),
Ali Akbar Heydari and Hossein Jabbari Khamnei, Department of Statistics, University of Tabriz.
