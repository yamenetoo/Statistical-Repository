"""
transforms.py
=============

Registry of monotone transformations ``Y = g(X)`` that map a baseline random
variable ``X`` into the unit interval (0, 1).

The density, distribution and quantile functions of ``Y`` follow from those
of ``X``:

* ``f_Y(y) = f_X(g^{-1}(y)) |d g^{-1}(y) / dy|``
* increasing ``g``: ``F_Y(y) = F_X(g^{-1}(y))`` and ``Q_Y(p) = g(Q_X(p))``
* decreasing ``g``: ``F_Y(y) = S_X(g^{-1}(y))`` and ``Q_Y(p) = g(Q_X(1 - p))``

Every transformation stores ``log |d g^{-1}(y) / dy|`` in a numerically
stable closed form, so densities stay accurate near 0 and 1.

The transformations ``rational``, ``exponential``, ``logit``, ``tanh``,
``probit`` and ``cloglog`` are those of the R package UnitTrans
(https://cran.r-project.org/package=UnitTrans); ``unit`` is the original
transform ``Y = 1 / (1 + X)`` of this package and remains the default.
"""

from dataclasses import dataclass
from typing import Callable, Dict, List, Union

import numpy as np
from scipy import special, stats

__all__ = [
    "Transformation",
    "trans_list",
    "get_transformation",
    "register_transformation",
    "forward_transformation",
    "inverse_transformation",
    "check_domain",
    "detect_transformations",
    "DOMAINS",
]

#: Admissible baseline domains: lower support bound required of X.
DOMAINS = ("nonneg", "positive", "real")


@dataclass(frozen=True)
class Transformation:
    """A monotone map ``g`` from the baseline scale into (0, 1).

    Attributes
    ----------
    name : str
        Registry key.
    formula, inverse : str
        Human-readable forward and inverse formulas.
    domain : {'nonneg', 'positive', 'real'}
        Support the baseline variable must lie in.
    decreasing : bool
        Whether ``g`` is decreasing.
    g, ginv, logjac : callable
        Forward map, inverse map and ``log |d g^{-1}(y) / dy|``.
    """

    name: str
    formula: str
    inverse: str
    domain: str
    decreasing: bool
    g: Callable[[np.ndarray], np.ndarray]
    ginv: Callable[[np.ndarray], np.ndarray]
    logjac: Callable[[np.ndarray], np.ndarray]

    def __repr__(self) -> str:
        mono = "decreasing" if self.decreasing else "increasing"
        return (f"Transformation({self.name!r}: {self.formula}; "
                f"inverse {self.inverse}; X in {self.domain}; {mono})")


def _arr(x):
    return np.asarray(x, dtype=float)


_REGISTRY: Dict[str, Transformation] = {
    "unit": Transformation(
        "unit", "Y = 1 / (1 + X)", "X = 1/Y - 1", "nonneg", True,
        g=lambda x: 1.0 / (1.0 + _arr(x)),
        ginv=lambda y: 1.0 / _arr(y) - 1.0,
        logjac=lambda y: -2.0 * np.log(_arr(y))),
    "rational": Transformation(
        "rational", "Y = X / (1 + X)", "X = Y / (1 - Y)", "nonneg", False,
        g=lambda x: _arr(x) / (1.0 + _arr(x)),
        ginv=lambda y: _arr(y) / (1.0 - _arr(y)),
        logjac=lambda y: -2.0 * np.log1p(-_arr(y))),
    "exponential": Transformation(
        "exponential", "Y = exp(-X)", "X = -log(Y)", "positive", True,
        g=lambda x: np.exp(-_arr(x)),
        ginv=lambda y: -np.log(_arr(y)),
        logjac=lambda y: -np.log(_arr(y))),
    "logit": Transformation(
        "logit", "Y = 1 / (1 + exp(-X))", "X = log(Y / (1 - Y))", "real", False,
        g=lambda x: special.expit(_arr(x)),
        ginv=lambda y: special.logit(_arr(y)),
        logjac=lambda y: -np.log(_arr(y)) - np.log1p(-_arr(y))),
    "tanh": Transformation(
        "tanh", "Y = 2 / (1 + exp(X)) = 1 - tanh(X/2)", "X = log(2/Y - 1)",
        "positive", True,
        g=lambda x: 2.0 * special.expit(-_arr(x)),
        ginv=lambda y: np.log(2.0 - _arr(y)) - np.log(_arr(y)),
        logjac=lambda y: np.log(2.0) - np.log(_arr(y)) - np.log(2.0 - _arr(y))),
    "probit": Transformation(
        "probit", "Y = Phi(X)", "X = Phi^{-1}(Y)", "real", False,
        g=lambda x: special.ndtr(_arr(x)),
        ginv=lambda y: special.ndtri(_arr(y)),
        logjac=lambda y: -stats.norm.logpdf(special.ndtri(_arr(y)))),
    "cloglog": Transformation(
        "cloglog", "Y = 1 - exp(-exp(X))", "X = log(-log(1 - Y))", "real", False,
        g=lambda x: -np.expm1(-np.exp(_arr(x))),
        ginv=lambda y: np.log(-np.log1p(-_arr(y))),
        logjac=lambda y: -np.log1p(-_arr(y)) - np.log(-np.log1p(-_arr(y)))),
}


def trans_list() -> List[Dict[str, object]]:
    """List the available transformations.

    Returns
    -------
    list of dict
        One dict per transformation with keys ``name``, ``forward``,
        ``inverse``, ``domain`` and ``decreasing``.
    """
    return [{"name": t.name, "forward": t.formula, "inverse": t.inverse,
             "domain": t.domain, "decreasing": t.decreasing}
            for t in _REGISTRY.values()]


def get_transformation(name: Union[str, Transformation]) -> Transformation:
    """Return the transformation called ``name`` (or ``name`` itself if it is
    already a :class:`Transformation`)."""
    if isinstance(name, Transformation):
        return name
    if name == "arcsech":  # old name used in early UnitTrans versions
        name = "tanh"
    try:
        return _REGISTRY[name]
    except (KeyError, TypeError):
        raise ValueError(f"Unknown transformation {name!r}. "
                         f"Available: {', '.join(_REGISTRY)}") from None


def register_transformation(trans: Transformation, overwrite: bool = False) -> None:
    """Add a user-defined transformation to the registry."""
    if trans.domain not in DOMAINS:
        raise ValueError(f"domain must be one of {DOMAINS}")
    if trans.name in _REGISTRY and not overwrite:
        raise ValueError(f"Transformation {trans.name!r} already exists; "
                         "pass overwrite=True to replace it.")
    _REGISTRY[trans.name] = trans


def forward_transformation(x, trans: Union[str, Transformation] = "unit") -> np.ndarray:
    """Map baseline values ``x`` into (0, 1)."""
    return get_transformation(trans).g(x)


def inverse_transformation(y, trans: Union[str, Transformation] = "unit") -> np.ndarray:
    """Map values ``y`` in (0, 1) back to the baseline scale."""
    return get_transformation(trans).ginv(y)


def _base_lower_bound(base_dist, shape_params=(), loc=0.0, scale=1.0) -> float:
    if isinstance(base_dist, str):
        base_dist = getattr(stats, base_dist)
    shapes = tuple(shape_params)
    if len(shapes) != base_dist.numargs:
        shapes = tuple(1.5 for _ in range(base_dist.numargs))
    try:
        lo, _ = base_dist.support(*shapes, loc=loc, scale=scale)
    except Exception:
        lo = base_dist.a * scale + loc
    return float(lo)


def check_domain(base_dist, trans: Union[str, Transformation] = "unit",
                 shape_params=(), loc: float = 0.0, scale: float = 1.0) -> bool:
    """Whether the baseline puts all its probability inside the domain of
    ``trans``.

    Distributions on the real line need a ``real``-domain transformation
    (``logit``, ``probit``, ``cloglog``); distributions on (0, inf) work
    with every transformation.
    """
    tr = get_transformation(trans)
    if tr.domain == "real":
        return True
    # A NaN bound (invalid parameters) cannot be judged here; scipy itself
    # then returns NaN densities.
    return not _base_lower_bound(base_dist, shape_params, loc, scale) < 0.0


def detect_transformations(base_dist, shape_params=(), loc: float = 0.0,
                           scale: float = 1.0) -> List[str]:
    """Names of the transformations admissible for a baseline distribution."""
    return [name for name in _REGISTRY
            if check_domain(base_dist, name, shape_params, loc, scale)]
