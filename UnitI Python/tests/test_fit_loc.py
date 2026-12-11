import numpy as np
import pytest

from unit_transform_dist import fit_unit_transform, make_unit_transform


@pytest.fixture
def weibull_sample():
    dist = make_unit_transform("weibull_min", base_shape_params=(2.0,))
    return dist.rvs(size=2000, random_state=1)


def test_fit_fixes_base_loc_at_zero_by_default(weibull_sample):
    fitted = fit_unit_transform(weibull_sample, "weibull_min")
    assert fitted.base_loc == 0.0
    assert abs(fitted.base_shape_params[0] - 2.0) < 0.15


def test_fitted_support_stays_in_unit_interval(weibull_sample):
    fitted = fit_unit_transform(weibull_sample, "weibull_min")
    draws = fitted.rvs(size=5000, random_state=2)
    assert np.all((draws > 0) & (draws < 1))


def test_floc_none_frees_location(weibull_sample):
    fitted = fit_unit_transform(weibull_sample, "weibull_min", floc=None)
    assert fitted.base_loc != 0.0


def test_user_floc_is_respected(weibull_sample):
    fitted = fit_unit_transform(weibull_sample, "gamma", floc=0.0)
    assert fitted.base_loc == 0.0
