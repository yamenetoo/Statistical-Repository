"""Quantile functions of base families and generator maps u -> g(u; lambda) of one-parameter extensions."""
import numpy as np
from scipy import stats as st


def weibull_q(u, k):
    """Weibull(shape k, scale 1) quantile function."""
    return (-np.log1p(-u)) ** (1.0 / k)


def gamma_q(u, a):
    """Gamma(shape a, scale 1) quantile function."""
    return st.gamma.ppf(u, a)


def normal_q(u):
    return st.norm.ppf(u)


def exponential_q(u):
    return -np.log1p(-u)


def lognormal_q(u, sigma):
    return np.exp(sigma * st.norm.ppf(u))


def gengamma_q(u, a, c):
    """Generalised gamma, density proportional to x^(a c - 1) exp(-x^c); contains gamma (c=1) and Weibull (a=1)."""
    return st.gengamma.ppf(u, a, c)


# Generator maps: Q_extended(u) = Q_base(g(u; lambda)); g(u; base value) = u.
def exponentiated(u, alpha):
    """Exponentiated-G: F = G^alpha. Base value alpha = 1."""
    return u ** (1.0 / alpha)


def kumaraswamy(u, a, b):
    """Kumaraswamy-G: F = 1 - (1 - G^a)^b. Base values a = b = 1."""
    return (1 - (1 - u) ** (1.0 / b)) ** (1.0 / a)


def marshall_olkin(u, alpha):
    """Marshall-Olkin: survival function alpha*S/(1-(1-alpha)*S). Base value alpha = 1."""
    return 1 - (1 - u) / (alpha + (1 - alpha) * (1 - u))


def transmuted(u, lam):
    """Quadratic rank transmutation: F = (1+lam) G - lam G^2, |lam| <= 1. Base value lam = 0."""
    if abs(lam) < 1e-12:
        return u
    return ((1 + lam) - np.sqrt((1 + lam) ** 2 - 4 * lam * u)) / (2 * lam)
