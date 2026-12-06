# shapenovelty

Shape distance and novelty indices for families of univariate distributions.
Companion code of *How new is a new distribution? Shape novelty indices and a first-order theory*
(M. Y. AL-Mohamad, A. A. Heydari, M. Lakestani, H. Jabbari Khamnei, H. Bevrani, H. Farnoudkia).

A *shape* is a law modulo location and scale. The shape distance is
`d_S(P,Q) = ||z_P - z_Q||`, with `z = (Q - mean)/sd` the standardised quantile function; it equals
`sqrt(2(1 - rho))`, with `rho` the correlation of the two quantile functions. On sets of shapes the
directed deviation `h(A -> B)` gives

* novelty `nu(N | C) = h(N -> union of catalogue C)`,
* generalisation `gamma(N | F0) = h(F0 -> N)` (zero when `N` contains `F0`),
* `delta`-redundancy: `nu(N | C) <= delta`,
* the first-order novelty rate `kappa` (Theorem 1): `dist(extended family, base family) = |eps| kappa + O(eps^2)`.

## Install

```bash
pip install "git+https://github.com/yamenetoo/Statistical-Repository.git#subdirectory=shapenovelty"
```

Needs numpy and scipy only. No random numbers anywhere.

## Quick use

```python
import numpy as np
import shapenovelty as sn
from shapenovelty import families as F

g = lambda lo, hi, m: np.geomspace(lo, hi, m)
weibull   = sn.shape_set(F.weibull_q, g(.4, 20, 300))
transmuted = sn.shape_set(lambda u, k, l: F.weibull_q(F.transmuted(u, l), k), g(.5, 10, 24), np.linspace(-1, 1, 41))

sn.novelty(transmuted, weibull)                                    # 0.022
sn.novelty_rate(F.weibull_q, F.exponentiated, 1.0, theta=(2.3,))   # 0.0336
```

## Examples (`examples/`)

| file | shows |
|---|---|
| `01_shape_distance.py` | `d_S` for uniform/normal (0.214), logistic/normal (0.090), Laplace/t6 (0.082) |
| `02_novelty_of_a_family.py` | novelty and redundancy of exponentiated, Marshall-Olkin, transmuted Weibull |
| `03_first_order_novelty_rate.py` | Theorem 1: `dist/eps -> kappa`; Kumaraswamy `b` is a scale parameter on a Weibull base |
| `04_reproduce_paper.py` | every number of the paper's tables (about 1-2 minutes) |

## Tests

```bash
pip install -e . pytest && pytest
```

## Notes

The grid is `u_k = k/(n+1)`, `k = 1..n`, `n = 49` by default (central 96% of the quantile function);
indices are relative to the stated catalogue and parameter ranges. Not a measure of merit of a family.

## Citation

Cite the paper above. Licence: MIT.
