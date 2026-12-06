"""How new is the transmuted Weibull? Novelty against Weibull, and against Weibull + gamma + log-normal."""
import numpy as np
import shapenovelty as sn
from shapenovelty import families as F

g = lambda lo, hi, m: np.geomspace(lo, hi, m)
weibull = sn.shape_set(F.weibull_q, g(.4, 20, 300))
gamma = sn.shape_set(F.gamma_q, g(.2, 100, 300))
lognormal = sn.shape_set(F.lognormal_q, g(.05, 2, 300))

new = {  # extended Weibull families over k in [0.5, 10] and the extension ranges below
    "exponentiated": sn.shape_set(lambda u, k, a: F.weibull_q(F.exponentiated(u, a), k), g(.5, 10, 24), g(.25, 4, 25)),
    "Marshall-Olkin": sn.shape_set(lambda u, k, a: F.weibull_q(F.marshall_olkin(u, a), k), g(.5, 10, 24), g(.25, 4, 25)),
    "transmuted": sn.shape_set(lambda u, k, l: F.weibull_q(F.transmuted(u, l), k), g(.5, 10, 24), np.linspace(-1, 1, 41)),
}
delta = 0.090   # the shape distance between a logistic and a normal law
for name, N in new.items():
    v1 = sn.novelty(N, weibull); v2 = sn.novelty(N, [weibull, gamma, lognormal])
    print("%-15s nu|Weibull %.3f   nu|Weibull,gamma,log-normal %.3f   redundant at delta=%.2f: %s"
          % (name, v1, v2, delta, sn.is_redundant(N, weibull, delta)))
