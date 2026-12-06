"""Reproduces every number in "How new is a new distribution? Shape novelty indices and a first-order theory".
Needs numpy and scipy only; no random numbers; runs in about 1-2 minutes."""
import numpy as np
from scipy import stats as st
from scipy.spatial.distance import cdist
from scipy.optimize import minimize_scalar

K = 49; U = np.arange(1, K + 1) / (K + 1)          # grid u_k = k/50
def std(Q):
    Q = Q - Q.mean(-1, keepdims=True); return Q / np.sqrt((Q ** 2).mean(-1, keepdims=True))
def h(A, B, ch=3000):                               # directed deviation h(A -> B) on the grid
    w = 0.0
    for i in range(0, len(A), ch): w = max(w, (cdist(A[i:i + ch], B) / np.sqrt(K)).min(1).max())
    return w
# base quantile functions and generator maps u -> g(u; lambda)
Qw = lambda u, k: (-np.log1p(-u)) ** (1 / k)
Qg = lambda u, a: st.gamma.ppf(u, a)
Qn = lambda u: st.norm.ppf(u)
Qe = lambda u: -np.log1p(-u)
expG = lambda u, al: u ** (1 / al)
kwG = lambda u, a, b: (1 - (1 - u) ** (1 / b)) ** (1 / a)
moG = lambda u, al: 1 - (1 - u) / (al + (1 - al) * (1 - u))
trG = lambda u, lam: u if abs(lam) < 1e-12 else ((1 + lam) - np.sqrt((1 + lam) ** 2 - 4 * lam * u)) / (2 * lam)

def resid(x, cols):                                 # grid-L2 distance from x to span(cols)
    V = np.asarray(cols).T; c = np.linalg.lstsq(V, x, rcond=None)[0]
    return np.sqrt(((x - V @ c) ** 2).mean())
def dq(f, x, e): return (f(x + e) - f(x - e)) / (2 * e)

def kappa_shape(base, gen, e0, k):                  # novelty rate kappa(theta) of Theorem 1, one shape parameter k
    Q0 = base(U, k); s = Q0.std()
    return resid(dq(lambda l: base(gen(U, l), k), e0, 1e-5), [np.ones(K), Q0, dq(lambda kk: base(U, kk), k, 1e-5 * k)]) / s
def kappa_noshape(base, gen, e0):                   # base family without shape parameter
    Q0 = base(U); s = Q0.std()
    return resid(dq(lambda l: base(gen(U, l)), e0, 1e-5), [np.ones(K), Q0]) / s

print("== Section 5: nested check, nu(F | GG) by mesh m ==")
gam = std(Qg(U[None, :], np.geomspace(.2, 100, 300)[:, None]))
wei = std(Qw(U[None, :], np.geomspace(.4, 20, 300)[:, None]))
lgn = std(np.exp(np.geomspace(.05, 2, 300)[:, None] * Qn(U)[None, :]))
def gg(m):
    a = np.unique(np.r_[np.geomspace(.2, 100, m), 1.0]); c = np.unique(np.r_[np.geomspace(.3, 20, m), 1.0])
    A, C = np.meshgrid(a, c, indexing='ij'); return std(st.gengamma.ppf(U[None, :], A.ravel()[:, None], C.ravel()[:, None]))
for m in (15, 30, 60, 120):
    G = gg(m); print(m, "Weibull %.3f gamma %.3f log-normal %.3f" % (h(wei, G), h(gam, G), h(lgn, G)))

print("\n== Theorem 1 check: dist(z_{k,1+eps}, Weibull)/eps -> kappa (exponentiated Weibull) ==")
def dist_local(z, k):
    f = lambda lk: np.sqrt(((z - std(Qw(U, np.exp(lk)))) ** 2).mean())
    return minimize_scalar(f, bounds=(np.log(k) - 1, np.log(k) + 1), method='bounded', options={'xatol': 1e-12}).fun
for k in (0.8, 2.3, 6.0):
    print("k=%.1f kappa=%.4f" % (k, kappa_shape(Qw, expG, 1.0, k)),
          [round(float(dist_local(std(Qw(expG(U, 1 + e), k)), k) / e), 4) for e in (.2, .1, .05, .025, .0125)])

print("\n== Table 1: novelty rate kappa (max over base shape range) ==")
ksW, ksG = np.geomspace(.5, 10, 60), np.geomspace(.3, 30, 60)
for nm, g in [('exponentiated alpha=1 (= Kw a=1)', lambda u, l: expG(u, l)), ('Kw b=1', lambda u, l: kwG(u, 1.0, l)),
              ('Marshall-Olkin alpha=1', moG), ('transmuted lambda=0', trG)]:
    e0 = 0.0 if 'transmuted' in nm else 1.0
    print("%-34s normal %.3f exponential %.3f gamma %.3f Weibull %.3f" % (nm, kappa_noshape(Qn, g, e0), kappa_noshape(Qe, g, e0),
          max(kappa_shape(Qg, g, e0, k) for k in ksG), max(kappa_shape(Qw, g, e0, k) for k in ksW)))

print("\n== Table 2: finite-range novelty of generalised Weibull families ==")
cat = np.vstack([wei, gam, lgn])
def net(fun, pars):
    grids = np.meshgrid(*pars, indexing='ij'); flat = [g.ravel() for g in grids]
    return std(np.array([fun(*v) for v in zip(*flat)]))
k_ = np.geomspace(.5, 10, 24); al = np.geomspace(.25, 4, 25)
fams = {'Exponentiated-Weibull': net(lambda k, a: Qw(expG(U, a), k), [k_, al]),
        'Marshall-Olkin-Weibull': net(lambda k, a: Qw(moG(U, a), k), [k_, al]),
        'Transmuted-Weibull': net(lambda k, l: Qw(trG(U, l), k), [k_, np.linspace(-1, 1, 41)]),
        'Kumaraswamy-Weibull': net(lambda k, a, b: Qw(kwG(U, a, b), k), [k_[::2], al[::2], al[::2]])}
for nm, Z in fams.items(): print("%-24s nu|Weibull %.3f  nu|Weibull,gamma,log-normal %.3f" % (nm, h(Z, wei), h(Z, cat)))

print("\n== Proposition 3 and reference distances ==")
u = (np.arange(1, 400001) - .5) / 400000
def z(q): q = q - q.mean(); return q / np.sqrt((q ** 2).mean())
d = lambda a, b: np.sqrt(np.mean((z(a) - z(b)) ** 2))
print("Laplace vs t6: d_S = %.3f (both skewness 0, excess kurtosis 3)" % d(st.laplace.ppf(u), st.t.ppf(u, 6)))
print("logistic-normal %.3f  uniform-normal %.3f  exponential-normal %.3f  Weibull(1)-Weibull(2) %.3f" % (
      d(st.logistic.ppf(u), Qn(u)), d(u, Qn(u)), d(Qe(u), Qn(u)), d(st.weibull_min.ppf(u, 1), st.weibull_min.ppf(u, 2))))

print("\n== Remark 2: scale-only quotient (z = Q/||Q||) ==")
def kappa_scale(base, gen, e0, k):
    Q0 = base(U, k); nrm = np.sqrt((Q0 ** 2).mean())
    return resid(dq(lambda l: base(gen(U, l), k), e0, 1e-5), [Q0, dq(lambda kk: base(U, kk), k, 1e-5 * k)]) / nrm
zs = lambda Q: Q / np.sqrt((Q ** 2).mean(-1, keepdims=True))
def dist_scale(zz, k):
    f = lambda lk: np.sqrt(((zz - zs(Qw(U, np.exp(lk)))) ** 2).mean())
    return minimize_scalar(f, bounds=(np.log(k) - 1, np.log(k) + 1), method='bounded', options={'xatol': 1e-12}).fun
for nm, g, e0 in [('exponentiated', expG, 1.0), ('Marshall-Olkin', moG, 1.0), ('transmuted', trG, 0.0)]:
    print(nm, "location-scale %.3f  scale-only %.3f" % (max(kappa_shape(Qw, g, e0, k) for k in ksW), max(kappa_scale(Qw, g, e0, k) for k in ksW)))
for k in (0.8, 2.3, 6.0):
    print("k=%.1f kappa_s=%.4f" % (k, kappa_scale(Qw, expG, 1.0, k)),
          [round(float(dist_scale(zs(Qw(expG(U, 1 + e), k)), k) / e), 4) for e in (.1, .05, .025, .0125)])
