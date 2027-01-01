"""Accelerated bounded profile MLE for reviewer experiments (opt-in).
Uses the original objective, bounds and five starts; exact analytical score
of the profiled objective, including the original large-tail approximation.
No changes to the public estimator. A different optimizer trajectory can
change weakly identified fits, so the validation gate is mandatory.
"""
import math
import time
import numpy as np
from scipy import optimize
from . import core

try:
    from numba import njit
    NUMBA = True
except Exception:
    NUMBA = False
    def njit(*args, **kwargs):
        return lambda f: f

REFERENCE = core.fit_profile
LOG2 = math.log(2.0)

@njit(cache=True)
def _l1m(v):
    if v < -LOG2:
        return math.log1p(-math.exp(v))
    return math.log(-math.expm1(v))

@njit(cache=True)
def _kernel(x,z0,z1,low,high):
    t=math.exp(z0); a=math.exp(z1)
    n=x.size
    G=0.; T=0.; D=0.; Gt=0.; Tt=0.; Ta=0.; Dt=0.
    for i in range(n):
        xx=x[i]; z=t*xx
        s=math.log1p(z/(t+1.))-z
        if s>=0. or not math.isfinite(s):
            return math.inf,0.,0.,high
        g=_l1m(s)
        ds=z/((t+1.)*(t+1.+z))-z
        dg=-math.exp(s-g)*ds
        if s < -35.:
            tail=z1+s; dtt=ds; dta=1.
        else:
            ag=a*g
            if ag>=0.:
                return math.inf,0.,0.,high
            tail=_l1m(ag)
            r=math.exp(ag-tail)
            dtt=-r*a*dg
            dta=-r*ag
        G+=g; T+=tail
        D+=2.*z0-math.log1p(t)+math.log1p(xx)-z
        Gt+=dg; Tt+=dtt; Ta+=dta
        Dt+=2.-t/(1.+t)-z
    b=min(high,max(low,-n/T if T<0. else high))
    ll=n*(z1+math.log(b))+D+(a-1.)*G+(b-1.)*T
    # Envelope theorem applies also when b is clipped to a fixed bound.
    gt=Dt+(a-1.)*Gt+(b-1.)*Tt
    ga=n+a*G+(b-1.)*Ta
    return -ll,-gt,-ga,b

def score(x,z,bounds=core.BOUNDS):
    x=np.ascontiguousarray(core._sample(x).ravel(),dtype=np.float64)
    lo,hi=map(float,bounds)
    f,g0,g1,b=_kernel(x,float(z[0]),float(z[1]),lo,hi)
    return float(f),np.array([g0,g1]),float(b)

def fit_profile(x,bounds=core.BOUNDS):
    x=np.ascontiguousarray(core._sample(x).ravel(),dtype=np.float64)
    lo,hi=map(float,bounds)
    if not 0<lo<hi: raise ValueError("invalid bounds")
    lb=np.log((lo,hi))
    def fun(z):
        f,g0,g1,_=_kernel(x,float(z[0]),float(z[1]),lo,hi)
        if not (np.isfinite(f) and np.isfinite(g0) and np.isfinite(g1)):
            return 1e100,np.zeros(2)
        return f,np.array([g0,g1])
    best=None
    for start in core.STARTS:
        opt=optimize.minimize(fun,np.clip(np.log(start),*lb),jac=True,
                              method="L-BFGS-B",bounds=[tuple(lb)]*2)
        if opt.success and np.isfinite(opt.fun) and opt.fun<1e90 and (best is None or opt.fun<best.fun):
            best=opt
    if best is None: return REFERENCE(x,bounds)
    th,a=np.exp(best.x)
    # Recompute using the original objective and profile b, not the JIT sum.
    lg,lt,lpdf=core._parts(x,th,a); ss=lt.sum()
    b=np.clip(-len(x)/ss if ss<0 else hi,lo,hi)
    ll=len(x)*(np.log(a)+np.log(b))+lpdf.sum()+(a-1)*lg.sum()+(b-1)*ss
    if not np.isfinite(ll) or abs(ll+best.fun)>1e-7*(1+abs(ll)):
        return REFERENCE(x,bounds)
    p=np.array([th,a,b])
    boundary=bool(np.any(np.isclose(p,lo,rtol=1e-4,atol=1e-9)|np.isclose(p,hi,rtol=1e-4)))
    return core.Fit(float(th),float(a),float(b),float(ll),boundary,True)

def original_objective(x,z,bounds=core.BOUNDS):
    th,a=np.exp(z); lg,lt,lpdf=core._parts(x,th,a); ss=lt.sum()
    b=np.clip(-len(x)/ss if ss<0 else bounds[1],*bounds)
    return -(len(x)*(np.log(a)+np.log(b))+lpdf.sum()+(a-1)*lg.sum()+(b-1)*ss)

def validate(seed=18584,per_cell=12):
    """Report actual objective, score, percentile and timing differences.
    Fail closed on materially worse optima or material percentile disagreement.
    Validation is empirical, not a proof of equality for every possible sample.
    """
    g=np.random.default_rng(seed)
    models=[(1,1.5,1.5),(1.5,2,1),(2,.75,2),(.818,33.24,.165),(1,1,1)]
    samples=[core.rvs(n,*p,rng=g) for p in models for n in (4,5,6,10,55,250)
             for _ in range(per_cell)]
    # Include external Weibull family for misspecification experiments.
    samples += [g.weibull(k,n) for k in (.8,1.5) for n in (5,10) for _ in range(per_cell)]
    # Compile before timing.
    score(samples[0],np.log([1.,1.]))
    score_errors=[]; obj_errors=[]
    for x in samples[::max(1,per_cell//2)]:
        for z in (np.log([.4,.7]),np.log([1.7,2.1])):
            f,grad,_=score(x,z)
            h=1e-5; eye=np.eye(2)
            fd=np.array([(original_objective(x,z+h*e)-original_objective(x,z-h*e))/(2*h) for e in eye])
            score_errors.append(float(np.max(np.abs(grad-fd)/(1+np.abs(fd)))))
            obj_errors.append(abs(f-original_objective(x,z))/(1+abs(f)))
    t=time.perf_counter(); old=[REFERENCE(x) for x in samples]; t0=time.perf_counter()-t
    t=time.perf_counter(); new=[fit_profile(x) for x in samples]; t1=time.perf_counter()-t
    losses=np.array([o.loglik-f.loglik for o,f in zip(old,new)])
    qerr=np.array([max(abs(math.log(float(core.ppf(u,*o.params)))-math.log(float(core.ppf(u,*f.params)))) for u in (.05,.10)) for o,f in zip(old,new)])
    bad=np.abs(qerr)>.02
    # More accurate likelihood optima may still alter the chart statistic:
    # report rather than silently equate results from different engines.
    report=dict(numba=NUMBA,samples=len(samples),max_score_relative_error=max(score_errors),
                max_objective_relative_error=max(obj_errors),reference_seconds=t0,
                accelerated_seconds=t1,speedup=t0/max(t1,1e-12),
                max_loglik_loss=float(max(losses)),max_loglik_gain=float(-min(losses)),
                max_log_quantile_difference=float(max(qerr)),p95_log_quantile_difference=float(np.quantile(qerr,.95)),
                fraction_quantile_difference_over_2pct=float(np.mean(bad)),
                boundary_disagreement=sum(o.boundary!=f.boundary for o,f in zip(old,new)))
    report["passed"]=bool(np.all(np.isfinite(qerr)) and max(score_errors)<2e-4 and max(obj_errors)<1e-9
                          and max(losses)<.005 and np.quantile(qerr,.95)<.02 and max(qerr)<.10)
    return report
