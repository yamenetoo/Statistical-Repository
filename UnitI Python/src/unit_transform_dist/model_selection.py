"""
model_selection.py
===================

Automatic selection of the best-fitting base distribution for a given
(0,1) sample: fits every candidate distribution (from the package registry,
or a user-supplied list) via MLE and ranks them by AIC/BIC/log-likelihood.
"""

from typing import List, Optional, Sequence, Union
import logging
import numpy as np
import numpy.typing as npt

from .core import UnitTransformDist, fit_unit_transform
from .extras import aic, bic, log_likelihood, ks_test
from .generate_all import candidate_distributions
from .transforms import Transformation, get_transformation, trans_list, check_domain

logger = logging.getLogger(__name__)

__all__ = ["auto_select_distribution", "fit_all", "best_model"]


def _as_transforms(transforms) -> List[Transformation]:
    if transforms == "all":
        return [get_transformation(t["name"]) for t in trans_list()]
    if isinstance(transforms, (str, Transformation)):
        return [get_transformation(transforms)]
    return [get_transformation(t) for t in transforms]


def auto_select_distribution(data: npt.ArrayLike, candidates: Optional[List[str]] = None,
                              criterion: str = "aic", top_n: Optional[int] = None,
                              transforms: Union[str, Sequence[str]] = "unit",
                              include_slow: bool = False):
    """
    Fit every candidate (baseline, transformation) pair to `data` by maximum
    likelihood and rank the results by an information criterion.

    Parameters
    ----------
    data : array_like
        Observations in (0,1).
    candidates : list of str, optional
        Names of scipy.stats baseline distributions to try. Defaults to every
        family admissible for each transformation: (0, inf) families for
        'unit', 'rational', 'exponential' and 'tanh', and also real-line
        families for 'logit', 'probit' and 'cloglog'.
    criterion : {'aic', 'bic', 'loglik'}, default 'aic'
        Ranking criterion (ascending for aic/bic, descending for loglik).
    top_n : int, optional
        If given, only return the top N results.
    transforms : str, list of str or 'all', default 'unit'
        Transformations to try (see :func:`trans_list`).
    include_slow : bool, default False
        Also try families whose fit takes minutes (e.g. studentized_range).

    Returns
    -------
    results : list of dict
        Each dict has keys: 'name', 'transform', 'dist', 'n_params', 'aic',
        'bic', 'loglik', 'ks_stat', 'ks_pvalue'. Sorted best-first.
    """
    data = np.asarray(data, dtype=float)
    if np.any((data <= 0) | (data >= 1)):
        raise ValueError("All data must lie in the open interval (0,1).")
    key = {"aic": "aic", "bic": "bic", "loglik": "loglik"}.get(criterion)
    if key is None:
        raise ValueError("criterion must be one of 'aic', 'bic', 'loglik'.")

    results = []
    for tr in _as_transforms(transforms):
        names = candidates if candidates is not None else candidate_distributions(
            tr, include_slow=include_slow)
        for name in names:
            try:
                if not check_domain(name, tr):
                    continue
                fitted = fit_unit_transform(data, name, transform=tr)
                # loc is fixed at 0 for (0, inf) transformations, free otherwise
                n_params = fitted.base_dist.numargs + (2 if tr.domain == "real" else 1)
                ll = log_likelihood(fitted, data)
                if not np.isfinite(ll):
                    continue
                aic_val = aic(fitted, data, n_params)
                bic_val = bic(fitted, data, n_params)
                try:
                    ks_stat, ks_p = ks_test(fitted, data)
                except Exception:
                    ks_stat, ks_p = np.nan, np.nan
                results.append({
                    "name": name,
                    "transform": tr.name,
                    "dist": fitted,
                    "n_params": n_params,
                    "loglik": ll,
                    "aic": aic_val,
                    "bic": bic_val,
                    "ks_stat": ks_stat,
                    "ks_pvalue": ks_p,
                })
            except Exception as e:
                logger.debug(f"Skipping {tr.name}/{name}: {e}")
                continue

    if not results:
        raise RuntimeError("No candidate distribution could be fit to the data.")

    results.sort(key=lambda r: r[key], reverse=(criterion == "loglik"))
    if top_n is not None:
        results = results[:top_n]
    return results


def fit_all(data: npt.ArrayLike, dists: Sequence[str] = ("gamma", "weibull_min", "lognorm", "expon"),
            transforms: Union[str, Sequence[str]] = "all", criterion: str = "aic"):
    """Fit every admissible pair of baseline in `dists` and transformation in
    `transforms`, ranked best-first (the analogue of UnitTrans::fit_all)."""
    return auto_select_distribution(data, candidates=list(dists), criterion=criterion,
                                    transforms=transforms)


def best_model(data: npt.ArrayLike, dists: Sequence[str] = ("gamma", "weibull_min", "lognorm", "expon"),
               transforms: Union[str, Sequence[str]] = "all", criterion: str = "aic"):
    """The best (baseline, transformation) pair by `criterion`: a fitted
    UnitTransformDist, with the full ranking in its ``ranking`` attribute."""
    ranking = fit_all(data, dists, transforms, criterion)
    best = ranking[0]["dist"]
    best.ranking = ranking
    return best
