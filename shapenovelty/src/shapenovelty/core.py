"""Shape distance and novelty indices for families of univariate distributions.

A *shape* is a law modulo location and scale. A law is represented by its standardised quantile function
z = (Q - mean) / sd on a grid u_k = k/(n+1), k = 1..n (the grid is the discretisation of L2(0,1)), and
d_S(P, Q) = ||z_P - z_Q||, which equals sqrt(2(1 - rho)) with rho the correlation of the two quantile functions.
"""
import numpy as np
from scipy.spatial.distance import cdist

DEFAULT_N = 49


def grid(n=DEFAULT_N):
    """Probability grid u_k = k/(n+1), k = 1..n (n = 49 gives the grid of the paper, epsilon = 0.02)."""
    return np.arange(1, n + 1) / (n + 1)


def standardise(Q):
    """Standardise quantile functions along the last axis: zero mean, unit L2 (grid) norm."""
    Q = np.asarray(Q, dtype=float)
    Q = Q - Q.mean(-1, keepdims=True)
    return Q / np.sqrt((Q ** 2).mean(-1, keepdims=True))


def shape_distance(Qa, Qb):
    """Shape distance d_S between two quantile functions evaluated on the same grid."""
    za, zb = standardise(Qa), standardise(Qb)
    return float(np.sqrt(((za - zb) ** 2).mean(-1)))


def shape_set(quantile, *param_axes, u=None):
    """Standardised quantile functions of a family over a parameter grid.

    quantile(u, *params) -> Q(u). Each element of param_axes is a 1-D array of values of one parameter;
    the full product grid is used. Returns an array of shape (n_points, len(u)).
    """
    u = grid() if u is None else u
    mesh = np.meshgrid(*[np.atleast_1d(a) for a in param_axes], indexing="ij")
    flat = [m.ravel() for m in mesh]
    return standardise(np.array([quantile(u, *p) for p in zip(*flat)]))


def directed_deviation(A, B, chunk=3000):
    """h(A -> B) = sup_{s in A} inf_{t in B} d_S(s, t) for arrays of standardised quantile functions."""
    A, B = np.atleast_2d(A), np.atleast_2d(B)
    n = A.shape[1]
    out = 0.0
    for i in range(0, len(A), chunk):
        out = max(out, (cdist(A[i:i + chunk], B) / np.sqrt(n)).min(1).max())
    return float(out)


def novelty(N, catalogue):
    """Novelty index nu(N | C) = h(N -> union of the catalogue's shapes). `catalogue` is an array or a list of arrays."""
    C = np.vstack(catalogue) if isinstance(catalogue, (list, tuple)) else np.atleast_2d(catalogue)
    return directed_deviation(N, C)


def generalisation(F0, N):
    """Generalisation index gamma(N | F0) = h(F0 -> N); zero exactly when N contains F0 (up to closure)."""
    return directed_deviation(F0, N)


def is_redundant(N, catalogue, delta):
    """True when nu(N | C) <= delta."""
    return novelty(N, catalogue) <= delta


def _resid(x, cols):
    V = np.asarray(cols).T
    c = np.linalg.lstsq(V, x, rcond=None)[0]
    return float(np.sqrt(((x - V @ c) ** 2).mean()))


def novelty_rate(base, generator, lam0, theta=(), u=None, h=1e-5):
    """First-order novelty rate kappa(theta) of Theorem 1 (location-scale quotient).

    base(u, *theta) is the base quantile function, generator(u, lam) the extension map with generator(u, lam0) = u.
    kappa = dist(Q_lambda, span{1, Q, Q_1, ..., Q_p}) / sd(Q): the residual standard deviation, in units of the
    base scale, of regressing the quantile sensitivity Q_lambda on a constant, Q and the base-parameter sensitivities.
    Then dist(extended family at lam0 + eps, base family) = |eps| * kappa + O(eps^2).
    """
    u = grid() if u is None else u
    theta = tuple(np.atleast_1d(theta).astype(float))
    Q0 = base(u, *theta)
    Q_lam = (base(generator(u, lam0 + h), *theta) - base(generator(u, lam0 - h), *theta)) / (2 * h)
    cols = [np.ones_like(u), Q0]
    for j, t in enumerate(theta):
        e = h * max(abs(t), 1.0)
        tp = list(theta); tm = list(theta); tp[j] += e; tm[j] -= e
        cols.append((base(u, *tp) - base(u, *tm)) / (2 * e))
    return _resid(Q_lam, cols) / float(Q0.std())
