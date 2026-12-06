import numpy as np
from scipy import stats as st
import shapenovelty as sn
from shapenovelty import families as F


def test_uniform_normal():
    u = (np.arange(1, 200001) - .5) / 200000
    assert abs(sn.shape_distance(u, st.norm.ppf(u)) - 0.2135) < 1e-3


def test_invariance_and_identity():
    u = sn.grid()
    assert sn.shape_distance(st.norm.ppf(u), 5 + 3 * st.norm.ppf(u)) < 1e-12
    assert abs(sn.shape_distance(F.weibull_q(u, 1), F.gamma_q(u, 1))) < 1e-9


def test_distance_formula_and_bound():
    u = sn.grid()
    a, b = F.weibull_q(u, 2.0), F.gamma_q(u, 3.0)
    rho = np.corrcoef(a, b)[0, 1]
    assert abs(sn.shape_distance(a, b) ** 2 - 2 * (1 - rho)) < 1e-12
    assert sn.shape_distance(a, b) <= np.sqrt(2)


def test_nested_family_has_zero_generalisation():
    w = sn.shape_set(F.weibull_q, np.geomspace(.5, 10, 20))
    ew = sn.shape_set(lambda u, k, a: F.weibull_q(F.exponentiated(u, a), k), np.geomspace(.5, 10, 20), [1.0, 2.0])
    assert sn.generalisation(w, ew) < 1e-9
    assert sn.novelty(ew, w) > 0.01


def test_novelty_rate_matches_paper():
    assert abs(sn.novelty_rate(F.weibull_q, F.exponentiated, 1.0, theta=(2.3,)) - 0.0336) < 5e-4
    assert sn.novelty_rate(F.weibull_q, lambda u, b: F.kumaraswamy(u, 1.0, b), 1.0, theta=(2.3,)) < 1e-6
