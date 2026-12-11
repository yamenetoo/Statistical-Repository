import numpy as np
import pytest
from scipy import integrate, special, stats

import unit_transform_dist as utd
from unit_transform_dist import (
    Transformation, best_model, check_domain, detect_transformations, fit_all,
    fit_unit_transform, get_transformation, make_unit_transform, register_transformation,
    trans_list,
)

ALL = [t["name"] for t in trans_list()]
POSITIVE_CASES = [("gamma", (2.5,)), ("weibull_min", (1.7,)), ("lognorm", (0.6,))]
REAL_CASES = [("norm", ()), ("logistic", ()), ("gumbel_l", ())]


def cases():
    for tr in ALL:
        real = get_transformation(tr).domain == "real"
        # real-line maps saturate quickly, so keep the baseline near 0 for them
        scale = 0.4 if real else 1.0
        for name, shp in POSITIVE_CASES:
            yield tr, name, shp, scale
        if real:
            for name, shp in REAL_CASES:
                yield tr, name, shp, 0.7


@pytest.mark.parametrize("tr, name, shp, scale", list(cases()))
def test_density_cdf_quantile_are_consistent(tr, name, shp, scale):
    d = make_unit_transform(name, shp, base_scale=scale, transform=tr)
    # The density integrates to the cdf. Checked up to the 90 % quantile:
    # cloglog compresses the upper tail of X into a band narrower than float
    # spacing below 1, where no quadrature is reliable.
    lo, hi = d.ppf(1e-12), d.ppf(0.9)
    pts = [p for p in d.ppf([0.01, 0.25, 0.5, 0.75]) if lo < p < hi]
    assert abs(integrate.quad(d.pdf, lo, hi, limit=400, points=pts)[0] - 0.9) < 1e-6
    # and is the derivative of the cdf
    y = d.ppf(np.array([0.05, 0.3, 0.6, 0.9]))
    h = 1e-6 * np.minimum(y, 1 - y)
    np.testing.assert_allclose(d.pdf(y), (d.cdf(y + h) - d.cdf(y - h)) / (2 * h), rtol=1e-4)
    u = np.array([0.01, 0.2, 0.5, 0.8, 0.99])
    np.testing.assert_allclose(d.cdf(d.ppf(u)), u, atol=1e-7)
    np.testing.assert_allclose(d.cdf(0.4) + d.sf(0.4), 1.0, atol=1e-12)


@pytest.mark.parametrize("tr, name, shp, scale", list(cases()))
def test_random_numbers_follow_the_distribution(tr, name, shp, scale):
    d = make_unit_transform(name, shp, base_scale=scale, transform=tr)
    x = d.rvs(size=3000, random_state=11)
    assert np.all((x >= 0) & (x <= 1))
    assert stats.kstest(x, d.cdf).pvalue > 1e-3


def test_known_closed_forms():
    y = np.linspace(0.05, 0.95, 7)
    # X ~ Exp(rate 3), Y = exp(-X) is Beta(3, 1)
    d = make_unit_transform("expon", base_scale=1 / 3, transform="exponential")
    np.testing.assert_allclose(d.pdf(y), stats.beta(3, 1).pdf(y), rtol=1e-10)
    # X ~ beta prime(a, b): X/(1+X) ~ Beta(a, b) and 1/(1+X) ~ Beta(b, a)
    d = make_unit_transform("betaprime", (2.0, 3.5), transform="rational")
    np.testing.assert_allclose(d.cdf(y), stats.beta(2.0, 3.5).cdf(y), rtol=1e-8)
    d = make_unit_transform("betaprime", (2.0, 3.5), transform="unit")
    np.testing.assert_allclose(d.cdf(y), stats.beta(3.5, 2.0).cdf(y), rtol=1e-8)
    # Probability integral transforms give U(0, 1)
    np.testing.assert_allclose(make_unit_transform("norm", transform="probit").cdf(y), y)
    np.testing.assert_allclose(make_unit_transform("logistic", transform="logit").cdf(y), y)
    np.testing.assert_allclose(make_unit_transform("gumbel_l", transform="cloglog").cdf(y), y)
    # tanh: P(Y <= y) = P(X >= log(2/y - 1))
    d = make_unit_transform("gamma", (2.0,), transform="tanh")
    np.testing.assert_allclose(d.cdf(y), stats.gamma(2.0).sf(np.log(2 / y - 1)))


def test_upper_tail_is_accurate():
    d = make_unit_transform("lognorm", (1.0,), transform="rational")
    p = d.sf(1 - 1e-10)
    assert p > 0 and np.isfinite(p)
    np.testing.assert_allclose(p, stats.lognorm(1.0).sf((1 - 1e-10) / 1e-10), rtol=1e-4)


@pytest.mark.parametrize("tr", ALL)
def test_forward_and_inverse_are_inverses(tr):
    t = get_transformation(tr)
    y = np.array([1e-6, 0.1, 0.5, 0.9, 1 - 1e-6])
    np.testing.assert_allclose(t.g(t.ginv(y)), y, rtol=1e-9)
    h = 1e-6
    num = np.log(np.abs((t.ginv(y[1:-1] + h) - t.ginv(y[1:-1] - h)) / (2 * h)))
    np.testing.assert_allclose(t.logjac(y[1:-1]), num, rtol=1e-5)


def test_fit_recovers_parameters_for_each_kind_of_transform():
    true = make_unit_transform("norm", base_loc=0.4, base_scale=1.3, transform="logit")
    y = true.rvs(size=4000, random_state=3)
    fitted = fit_unit_transform(y, "norm", transform="logit")
    assert abs(fitted.base_loc - 0.4) < 0.1 and abs(fitted.base_scale - 1.3) < 0.1

    true = make_unit_transform("gamma", (3.0,), base_scale=0.5, transform="exponential")
    y = true.rvs(size=4000, random_state=4)
    fitted = fit_unit_transform(y, "gamma", transform="exponential")
    assert fitted.base_loc == 0.0
    assert abs(fitted.base_shape_params[0] - 3.0) < 0.3


def test_domain_checks():
    assert check_domain("gamma", "unit") and check_domain("norm", "logit")
    assert not check_domain("norm", "unit")
    assert set(detect_transformations("norm")) == {"logit", "probit", "cloglog"}
    assert set(detect_transformations("gamma")) == set(ALL)
    with pytest.raises(ValueError):
        make_unit_transform("norm", transform="rational")
    with pytest.raises(ValueError):
        fit_unit_transform(np.array([0.2, 0.5, 0.7]), "norm", transform="tanh")
    with pytest.raises(ValueError):
        get_transformation("nope")
    assert get_transformation("arcsech").name == "tanh"


def test_frozen_distribution_keeps_transform():
    d = make_unit_transform("gamma", (2.0,), transform="probit")
    frozen = d()
    assert frozen.dist.transform.name == "probit"
    np.testing.assert_allclose(frozen.cdf(0.3), d.cdf(0.3))


def test_register_custom_transformation():
    sq = Transformation(
        "test_sqrt_exp", "Y = exp(-X^2)", "X = sqrt(-log Y)", "nonneg", True,
        g=lambda x: np.exp(-np.square(x)),
        ginv=lambda y: np.sqrt(-np.log(y)),
        logjac=lambda y: -np.log(2 * y * np.sqrt(-np.log(y))))
    register_transformation(sq)
    with pytest.raises(ValueError):
        register_transformation(sq)
    d = make_unit_transform("halfnorm", transform="test_sqrt_exp")
    assert abs(integrate.quad(d.pdf, 0, 1, limit=200)[0] - 1) < 1e-6


def test_model_selection_over_transforms():
    y = make_unit_transform("norm", base_loc=-0.5, base_scale=0.8, transform="logit") \
        .rvs(size=1500, random_state=9)
    ranking = fit_all(y, dists=("norm", "gamma", "lognorm"), transforms="all")
    # logit-normal is the same family as unit-lognormal and rational-lognormal
    # (1/Y - 1 = exp(-logit Y), Y/(1 - Y) = exp(logit Y)), so the three tie at the top
    top = {(r["transform"], r["name"]) for r in ranking[:3]}
    assert top == {("logit", "norm"), ("unit", "lognorm"), ("rational", "lognorm")}
    np.testing.assert_allclose([r["loglik"] for r in ranking[:3]], ranking[0]["loglik"],
                               rtol=1e-5)
    assert {r["transform"] for r in ranking} >= {"unit", "logit", "probit"}
    assert all(r["transform"] in ("logit", "probit", "cloglog")
               for r in ranking if r["name"] == "norm")
    best = best_model(y, dists=("norm", "gamma"), transforms=["logit", "probit", "unit"])
    assert best.transform.name == "logit" and best.base_dist.name == "norm"
    assert len(best.ranking) >= 3


def test_default_transform_is_unchanged():
    d = make_unit_transform("gamma", base_shape_params=(2.5,))
    assert d.transform.name == "unit"
    assert abs(d.pdf(0.3) - 2.888901122611483) < 1e-12
