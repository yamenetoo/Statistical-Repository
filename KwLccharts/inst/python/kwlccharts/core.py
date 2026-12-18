"""KwL primitives and maximum likelihood, with a vectorized SA estimator."""
from dataclasses import dataclass
import numpy as np
from scipy import optimize, special, integrate

BOUNDS = (1e-3, 50.)
STARTS = [(1,1),(.5,1),(2,1),(1,2),(1,.5)]

def _params(theta,a,b):
    if not all(np.isfinite(v) and v > 0 for v in (theta,a,b)):
        raise ValueError("theta, a and b must be finite and positive")

def _log1mexp(z):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(z < -np.log(2), np.log1p(-np.exp(z)), np.log(-np.expm1(z)))

def _parts(x,theta,a):
    z=theta*x
    ls=np.log1p(z/(theta+1))-z
    lg=_log1mexp(ls)
    ltail=_log1mexp(a*lg)
    # First-order tail expansion avoids underflow in 1-G**a.
    ltail=np.where(ls < -35, np.log(a)+ls, ltail)
    logg=2*np.log(theta)-np.log1p(theta)+np.log1p(x)-z
    return lg,ltail,logg

def logpdf(x,theta,a,b):
    _params(theta,a,b)
    x=np.asarray(x,float); safe=np.where((x>0)&np.isfinite(x),x,1.)
    lg,lt,logg=_parts(safe,theta,a)
    out=np.log(a)+np.log(b)+logg+(a-1)*lg+(b-1)*lt
    zero=np.inf if a<1 else (np.log(b)+2*np.log(theta)-np.log1p(theta) if a==1 else -np.inf)
    return np.where(np.isnan(x),np.nan,np.where(x==0,zero,np.where((x>0)&np.isfinite(x),out,-np.inf)))

def pdf(x,theta,a,b):
    return np.exp(logpdf(x,theta,a,b))

def logsf(x,theta,a,b):
    _params(theta,a,b)
    x=np.asarray(x,float); safe=np.where((x>0)&np.isfinite(x),x,1.)
    out=b*_parts(safe,theta,a)[1]
    return np.where(np.isnan(x),np.nan,np.where(np.isposinf(x),-np.inf,np.where(x<=0,0.,out)))

def sf(x,theta,a,b):
    return np.exp(logsf(x,theta,a,b))

def cdf(x,theta,a,b):
    return -np.expm1(logsf(x,theta,a,b))

def cumhazard(x,theta,a,b):
    return -logsf(x,theta,a,b)

def hazard(x,theta,a,b):
    return np.exp(logpdf(x,theta,a,b)-logsf(x,theta,a,b))

def ppf(u,theta,a,b):
    """Lambert W(-1) inversion, with log-equation Newton fallback for extreme tails."""
    _params(theta,a,b); u=np.asarray(u,float)
    if np.any(~np.isfinite(u)|(u<0)|(u>1)):
        raise ValueError("probabilities must be in [0,1]")
    v=np.where((u>0)&(u<1),u,.5)
    logq=np.log1p(-v)/b
    lg=_log1mexp(logq)/a
    target=np.where(logq < -35,-logq+np.log(a),-_log1mexp(lg))
    arg=-np.exp(np.log1p(theta)-(theta+1)-target)
    w=special.lambertw(arg,-1).real
    z=-(w+theta+1)
    # Newton solve z - log1p(z/(theta+1)) = target using a monotone bracket.
    lo=np.zeros_like(target); hi=target*(theta+1)/theta
    bad=(~np.isfinite(z))|(z<=0)|(target<1e-5)
    if np.any(bad):
        t=target[bad]; l=lo[bad]; h=hi[bad]
        for _ in range(70):
            m=(l+h)/2
            f=m-np.log1p(m/(theta+1))
            l=np.where(f<t,m,l); h=np.where(f>=t,m,h)
        z=np.array(z); z[bad]=(l+h)/2
    return np.where(u==0,0.,np.where(u==1,np.inf,z/theta))

def rvs(size,theta,a,b,rng=None):
    rng=np.random.default_rng(rng)
    u=np.maximum(rng.random(size),np.finfo(float).tiny)
    return ppf(u,theta,a,b)

def moment(order,theta,a,b):
    _params(theta,a,b)
    if order<0: raise ValueError("order must be nonnegative")
    if order==0: return 1.
    return integrate.quad(lambda x: order*x**(order-1)*float(sf(x,theta,a,b)),0,np.inf)[0]

def mean(theta,a,b):
    return moment(1,theta,a,b)

def variance(theta,a,b):
    return moment(2,theta,a,b)-mean(theta,a,b)**2

def _sample(x):
    x=np.asarray(x,float)
    if x.size==0 or np.any(~np.isfinite(x)|(x<=0)):
        raise ValueError("sample must be finite, nonempty and strictly positive")
    return x

@dataclass(frozen=True)
class Fit:
    theta: float
    a: float
    b: float
    loglik: float
    boundary: bool
    converged: bool
    @property
    def params(self): return (self.theta,self.a,self.b)

def fit_profile(x,bounds=BOUNDS):
    """Profile b analytically, then optimize log(theta), log(a) from five starts."""
    x=_sample(x).ravel()
    low,high=map(float,bounds)
    if not (0<low<high): raise ValueError("invalid bounds")
    logbounds=(np.log(low),np.log(high))
    def evaluate(z,details=False):
        th,a=np.exp(z); lg,lt,lpdf=_parts(x,th,a)
        ss=lt.sum()
        b=np.clip(-len(x)/ss if ss<0 else high,low,high)
        ll=len(x)*(np.log(a)+np.log(b))+lpdf.sum()+(a-1)*lg.sum()+(b-1)*ss
        return (th,a,b,ll) if details else (-ll if np.isfinite(ll) else 1e100)
    best=None
    for start in STARTS:
        opt=optimize.minimize(evaluate,np.clip(np.log(start),*logbounds),method="L-BFGS-B",bounds=[logbounds]*2)
        if opt.success and np.isfinite(opt.fun) and (best is None or opt.fun<best.fun): best=opt
    if best is None: raise RuntimeError("no converged profile fit")
    th,a,b,ll=evaluate(best.x,True)
    p=np.array([th,a,b])
    boundary=bool(np.any(np.isclose(p,low,rtol=1e-4,atol=1e-9)|np.isclose(p,high,rtol=1e-4)))
    return Fit(float(th),float(a),float(b),float(ll),boundary,True)

def fit_anchored_batch(x,a,b,bounds=BOUNDS,iterations=40):
    """Batch bounded maximization on log theta; compares boundary values explicitly.

    Golden-section search is the reference vectorized implementation. For rare
    multimodal profiles use fit_anchored_checked, which scans multiple brackets.
    """
    _params(1,a,b)
    x=_sample(x); x=np.atleast_2d(x)
    low,high=map(float,bounds)
    if not 0<low<high: raise ValueError("invalid bounds")
    l=np.full(x.shape[:-1],np.log(low)); h=np.full_like(l,np.log(high))
    ratio=(np.sqrt(5)-1)/2
    def ll(z):
        th=np.exp(z)[...,None]; lg,lt,logg=_parts(x,th,a)
        return np.sum(logg+(a-1)*lg+(b-1)*lt,axis=-1)
    for _ in range(iterations):
        c=h-ratio*(h-l); d=l+ratio*(h-l)
        left=ll(c)>ll(d); l=np.where(left,l,c); h=np.where(left,d,h)
    mid=(l+h)/2
    candidates=np.stack([mid,np.full_like(mid,np.log(low)),np.full_like(mid,np.log(high))])
    values=np.stack([ll(c) for c in candidates])
    return np.exp(np.take_along_axis(candidates,np.argmax(values,axis=0)[None,...],axis=0)[0])

def fit_anchored(x,a,b,bounds=BOUNDS):
    x=_sample(x).ravel(); th=float(fit_anchored_batch(x,a,b,bounds)[0])
    return Fit(th,a,b,float(logpdf(x,th,a,b).sum()),bool(np.isclose(th,bounds[0]) or np.isclose(th,bounds[1])),True)

def fit_anchored_checked(x,a,b,bounds=BOUNDS):
    x=_sample(x).ravel(); grid=np.linspace(*np.log(bounds),65)
    f=lambda z: -float(logpdf(x,np.exp(z),a,b).sum())
    vals=np.array([f(z) for z in grid])
    candidates=[(vals[0],grid[0]),(vals[-1],grid[-1])]
    for i in range(1,len(grid)-1):
        if vals[i]<=min(vals[i-1],vals[i+1]):
            res=optimize.minimize_scalar(f,bounds=(grid[i-1],grid[i+1]),method="bounded")
            candidates.append((res.fun,res.x))
    val,z=min(candidates)
    th=float(np.exp(z))
    return Fit(th,a,b,-float(val),bool(np.isclose(th,bounds[0]) or np.isclose(th,bounds[1])),True)
