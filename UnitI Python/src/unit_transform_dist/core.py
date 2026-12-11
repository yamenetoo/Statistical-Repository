from typing import Tuple, Union, Optional, Any
import numpy as np
import numpy.typing as npt
from scipy import stats
from scipy.stats import rv_continuous
from scipy.optimize import minimize
import logging

from .transforms import Transformation, get_transformation, check_domain

logger = logging.getLogger(__name__)


class FittingError(Exception):
    pass


class UnitTransformDist(rv_continuous):
    """Distribution of ``Y = g(X)`` on (0, 1) for a baseline ``X``.

    Parameters
    ----------
    base_dist : scipy.stats continuous distribution
        Baseline distribution of ``X``.
    base_shape_params, base_loc, base_scale
        Parameters of the baseline.
    transform : str or Transformation, default 'unit'
        The map ``g``; see :func:`trans_list`. ``'unit'`` is
        ``Y = 1/(1 + X)``.
    """

    def __init__(self, base_dist: Any, base_shape_params: Tuple[float, ...] = (),
                 base_loc: float = 0.0, base_scale: float = 1.0,
                 name: str = "unit_transform",
                 transform: Union[str, Transformation] = "unit", **kwargs):
        kwargs.setdefault("a", 0.0)
        kwargs.setdefault("b", 1.0)
        kwargs.setdefault("name", name)
        super().__init__(**kwargs)
        self.base_dist = base_dist
        self.base_shape_params = tuple(base_shape_params)
        self.base_loc = base_loc
        self.base_scale = base_scale
        self.transform = get_transformation(transform)
        if len(self.base_shape_params) == base_dist.numargs:
            if not check_domain(base_dist, self.transform, self.base_shape_params):
                raise ValueError(
                    f"The baseline {base_dist.name} is supported on the whole real line, "
                    f"outside the domain of the {self.transform.name!r} transformation; "
                    "use a real-line transformation ('logit', 'probit' or 'cloglog').")

    # ``rv_continuous`` copies instances when frozen; keep extra attributes.
    def _updated_ctor_param(self):
        dct = super()._updated_ctor_param()
        dct.update(base_dist=self.base_dist, base_shape_params=self.base_shape_params,
                   base_loc=self.base_loc, base_scale=self.base_scale,
                   transform=self.transform)
        return dct

    def _base_args(self):
        return dict(loc=self.base_loc, scale=self.base_scale)

    def _base_pdf(self, x: npt.ArrayLike) -> np.ndarray:
        return self.base_dist.pdf(x, *self.base_shape_params, **self._base_args())

    def _base_cdf(self, x: npt.ArrayLike) -> np.ndarray:
        return self.base_dist.cdf(x, *self.base_shape_params, **self._base_args())

    def _base_ppf(self, q: npt.ArrayLike) -> np.ndarray:
        return self.base_dist.ppf(q, *self.base_shape_params, **self._base_args())

    def _logpdf(self, y: npt.ArrayLike) -> np.ndarray:
        y = np.asarray(y, dtype=float)
        tr = self.transform
        with np.errstate(divide="ignore", invalid="ignore"):
            out = (self.base_dist.logpdf(tr.ginv(y), *self.base_shape_params,
                                         **self._base_args()) + tr.logjac(y))
        return np.where((y > 0) & (y < 1), out, -np.inf)

    def _pdf(self, y: npt.ArrayLike) -> np.ndarray:
        return np.exp(self._logpdf(y))

    def _cdf(self, y: npt.ArrayLike) -> np.ndarray:
        y = np.asarray(y, dtype=float)
        tr = self.transform
        x = tr.ginv(y)
        if tr.decreasing:
            out = self.base_dist.sf(x, *self.base_shape_params, **self._base_args())
        else:
            out = self.base_dist.cdf(x, *self.base_shape_params, **self._base_args())
        return np.clip(out, 0.0, 1.0)

    def _sf(self, y: npt.ArrayLike) -> np.ndarray:
        y = np.asarray(y, dtype=float)
        tr = self.transform
        x = tr.ginv(y)
        if tr.decreasing:
            out = self.base_dist.cdf(x, *self.base_shape_params, **self._base_args())
        else:
            out = self.base_dist.sf(x, *self.base_shape_params, **self._base_args())
        return np.clip(out, 0.0, 1.0)

    def _ppf(self, q: npt.ArrayLike) -> np.ndarray:
        q = np.asarray(q, dtype=float)
        tr = self.transform
        if tr.decreasing:
            x_q = self.base_dist.isf(q, *self.base_shape_params, **self._base_args())
        else:
            x_q = self.base_dist.ppf(q, *self.base_shape_params, **self._base_args())
        return tr.g(x_q)

    def _isf(self, q: npt.ArrayLike) -> np.ndarray:
        q = np.asarray(q, dtype=float)
        tr = self.transform
        if tr.decreasing:
            x_q = self.base_dist.ppf(q, *self.base_shape_params, **self._base_args())
        else:
            x_q = self.base_dist.isf(q, *self.base_shape_params, **self._base_args())
        return tr.g(x_q)

    def _rvs(self, *args, size: Optional[int] = None, random_state: Optional[Any] = None) -> np.ndarray:
        x = self.base_dist.rvs(*self.base_shape_params, **self._base_args(),
                               size=size, random_state=random_state)
        return self.transform.g(x)

    def fit(self, data: npt.ArrayLike, **kwargs) -> Tuple[float, ...]:
        """Fit the baseline to ``X = g^{-1}(Y)`` by maximum likelihood.

        For transformations defined on (0, inf) (``unit``, ``rational``,
        ``exponential``, ``tanh``) the baseline location is fixed at 0 by
        default (``floc=0``), since a free location could push ``X`` below 0
        and the support of ``Y`` outside (0, 1); pass ``floc=None`` to
        estimate it freely. For real-line transformations the location is
        free by default.
        """
        data = np.asarray(data)
        if np.any((data <= 0) | (data >= 1)):
            raise ValueError("All data must be in the open interval (0,1).")
        x = self.transform.ginv(data)
        if self.transform.domain != "real":
            kwargs.setdefault("floc", 0.0)
        if "floc" in kwargs and kwargs["floc"] is None:
            del kwargs["floc"]
        if hasattr(self.base_dist, 'fit'):
            try:
                return self.base_dist.fit(x, **kwargs)
            except Exception as e:
                raise FittingError(f"Base distribution fit failed: {e}")
        # Generic optimizer
        num_params = self.base_dist.numargs + 2
        x_std = np.std(x) or 1.0
        x0 = np.ones(num_params)
        x0[-2] = 0.0
        x0[-1] = x_std
        bounds = [(1e-8, None)] * self.base_dist.numargs + [(None, None), (1e-8, None)]

        floc = kwargs.get("floc")
        if floc is not None:
            x0[-2] = floc
            bounds[-2] = (floc, floc)

        def neg_log_likelihood(params):
            shape_params = tuple(params[:-2])
            loc = params[-2]
            scale = params[-1]
            if scale <= 0:
                return 1e10
            try:
                logpdf = self.base_dist.logpdf(x, *shape_params, loc=loc, scale=scale)
                return -np.sum(logpdf)
            except Exception:
                return 1e10

        result = minimize(neg_log_likelihood, x0, bounds=bounds, method='L-BFGS-B')
        if not result.success:
            raise FittingError(f"Optimization failed: {result.message}")
        return tuple(result.x)


def _dist_name(base_dist_name: str, transform: Transformation, suffix: str = "") -> str:
    prefix = "unit" if transform.name == "unit" else transform.name
    return f"{prefix}_{base_dist_name}{suffix}"


def make_unit_transform(base_dist_name: str, base_shape_params: Tuple[float, ...] = (),
                        base_loc: float = 0.0, base_scale: float = 1.0,
                        transform: Union[str, Transformation] = "unit") -> UnitTransformDist:
    """Build the distribution of ``Y = g(X)`` for ``X ~ scipy.stats.<base_dist_name>``."""
    base_dist = getattr(stats, base_dist_name)
    tr = get_transformation(transform)
    return UnitTransformDist(base_dist=base_dist,
                             base_shape_params=base_shape_params,
                             base_loc=base_loc,
                             base_scale=base_scale,
                             name=_dist_name(base_dist_name, tr),
                             transform=tr)


def fit_unit_transform(data: npt.ArrayLike, base_dist_name: str,
                       transform: Union[str, Transformation] = "unit",
                       **kwargs) -> UnitTransformDist:
    """Fit ``Y = g(X)`` with ``X ~ scipy.stats.<base_dist_name>`` by maximum likelihood."""
    base_dist = getattr(stats, base_dist_name)
    tr = get_transformation(transform)
    if not check_domain(base_dist, tr):
        raise ValueError(f"{base_dist_name} is not supported on (0, inf); use a "
                         "real-line transformation ('logit', 'probit' or 'cloglog').")
    temp_dist = UnitTransformDist(base_dist=base_dist, name=_dist_name(base_dist_name, tr),
                                  transform=tr)
    params = temp_dist.fit(data, **kwargs)
    n_shape = base_dist.numargs
    shape_params = params[:n_shape]
    loc = params[-2] if len(params) >= 2 else 0.0
    scale = params[-1] if len(params) >= 1 else 1.0
    return UnitTransformDist(
        base_dist=base_dist,
        base_shape_params=shape_params,
        base_loc=loc,
        base_scale=scale,
        name=_dist_name(base_dist_name, tr, "_fitted"),
        transform=tr,
    )
