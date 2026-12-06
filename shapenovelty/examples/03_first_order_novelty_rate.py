"""Theorem 1: dist(extended family, base family) = |eps| * kappa + O(eps^2)."""
import numpy as np
import shapenovelty as sn
from shapenovelty import families as F

k = 2.3
kappa = sn.novelty_rate(F.weibull_q, F.exponentiated, 1.0, theta=(k,))
print("exponentiated Weibull at k=%.1f: kappa = %.4f" % (k, kappa))
base = sn.shape_set(F.weibull_q, np.geomspace(.5, 10, 4000))
for eps in (0.2, 0.1, 0.05, 0.025):
    z = sn.shape_set(lambda u, kk: F.weibull_q(F.exponentiated(u, 1 + eps), kk), [k])
    print("eps=%.3f   dist/eps = %.4f" % (eps, sn.directed_deviation(z, base) / eps))
print("Kumaraswamy b-direction on a Weibull base (a scale parameter): kappa = %.1e"
      % sn.novelty_rate(F.weibull_q, lambda u, b: F.kumaraswamy(u, 1.0, b), 1.0, theta=(k,)))
