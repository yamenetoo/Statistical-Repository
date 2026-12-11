# Getting started

## Installation

```bash
pip install unit-transform-dist
```

Python 3.10 or newer; depends on NumPy, SciPy, pandas and matplotlib.

## A first example

```python
import unit_transform_dist as utd

# Y = 1/(1+X) with X ~ gamma(2.5)  (the default "unit" transform)
d = utd.make_unit_transform("gamma", 2.5)
d.pdf(0.3), d.cdf(0.3), d.ppf(0.5)
y = d.rvs(500, random_state=1)

# fit it back
fitted = utd.fit_unit_transform(y, "gamma")
print(fitted.base_shape_params, fitted.base_scale)
```

## Choosing another transformation

```python
d = utd.make_unit_transform("gamma", 2.5, transform="exponential")   # Y = exp(-X)
d.mean()                                                              # 2**-2.5
```

See [Transformations](transformations.md) for the full list.
