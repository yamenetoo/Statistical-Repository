"""Rank-based limits, independent evaluation and estimated-parameter calibration."""
from dataclasses import dataclass
import numpy as np
from scipy import stats
from .core import fit_profile,fit_anchored_batch,ppf,rvs

@dataclass(frozen=True)
class RankDesign:
    B: int
    k: int
    alpha: float
    achieved: float
    @property
    def marginal_arl(self): return 1/self.achieved

def rank_design(alpha=.0027,k=27,B=None):
    if not 0<alpha<1 or int(k)!=k or k<1: raise ValueError("invalid alpha or rank")
    B=int(round(2*k/alpha))-1 if B is None else B
    if int(B)!=B or B<2*k: raise ValueError("B must be an integer >= 2*k")
    return RankDesign(int(B),int(k),float(alpha),2*k/(B+1))

@dataclass(frozen=True)
class Limits:
    lower: float
    upper: float
    design: RankDesign
    method: str
    percentile: float
    params: tuple
    ties: bool
    boundary_count: int
    @property
    def displayed(self):
        if self.method=="SA":
            # Reverse limits because percentile decreases with theta.
            a,b=self.params[1:]
            return float(ppf(self.percentile,self.upper,a,b)),float(ppf(self.percentile,self.lower,a,b))
        return self.lower,self.upper

def statistic(x,method,params,u=.05):
    x=np.atleast_2d(x)
    if method=="SA": return fit_anchored_batch(x,*params[1:])
    if method=="FR":
        return np.array([float(ppf(u,*fit_profile(row).params)) for row in x])
    raise ValueError("method must be SA or FR")

def limits_from_statistics(values,design,method,params,u=.05):
    s=np.sort(np.asarray(values,float))
    if len(s)!=design.B or not np.isfinite(s).all(): raise ValueError("exactly B finite statistics required")
    # Ties invalidate the continuous rank equality; report, never discard.
    ties=bool(np.any(np.diff(s)==0))
    boundaries=int(np.sum(np.isclose(s,.001)|np.isclose(s,50))) if method=="SA" else 0
    return Limits(float(s[design.k-1]),float(s[-design.k]),design,method,u,tuple(params),ties,boundaries)

def build_chart(params,n=5,alpha=.0027,k=27,B=None,method="SA",u=.05,rng=None):
    design=rank_design(alpha,k,B); rng=np.random.default_rng(rng)
    vals=statistic(rvs((design.B,n),*params,rng=rng),method,params,u)
    return limits_from_statistics(vals,design,method,params,u)

def alarm(values,chart):
    v=np.asarray(values); return (v<chart.lower)|(v>chart.upper)

def binomial_ci(hits,total,confidence=.95,one_sided=False):
    if not 0<=hits<=total or total<=0: raise ValueError("invalid binomial counts")
    tail=(1-confidence)/(1 if one_sided else 2)
    lo=0. if hits==0 or one_sided else stats.beta.ppf(tail,hits,total-hits+1)
    hi=1. if hits==total else stats.beta.ppf(1-tail,hits+1,total-hits)
    return float(lo),float(hi)

def performance(values,chart,confidence=.95):
    v=np.asarray(values); h=int(alarm(v,chart).sum()); m=v.size
    lo,hi=binomial_ci(h,m,confidence)
    p=h/m
    return dict(hits=h,trials=m,p=p,p_lo=lo,p_hi=hi,arl=1/p if p else np.inf,
                arl_lo=1/hi,arl_hi=1/lo if lo else np.inf,
                mcse=float(np.sqrt(p*(1-p)/m)))

def evaluate(chart,true_params,n=5,M=100000,rng=None):
    vals=statistic(rvs((M,n),*true_params,rng=rng),chart.method,chart.params,chart.percentile)
    return performance(vals,chart)

def calibrate_phase1(history,n=5,alpha=.0027,k=27,B=None,R=100,M=20000,
                     mode="guaranteed",target=None,coverage=.9,rng=None,progress=None):
    """Nested parametric bootstrap, largest attainable rank meeting target.

    Uses same B for inner and final limits; returns infeasible explicitly.
    The guarantee is a bootstrap target, not a proof of finite-sample coverage.
    """
    if mode not in ("median","guaranteed"): raise ValueError("invalid mode")
    if not 0<coverage<1 or R<1 or M<1: raise ValueError("invalid calibration settings")
    rng=np.random.default_rng(rng); history=np.asarray(history,float).ravel()
    fitted=fit_profile(history); params=fitted.params
    design=rank_design(alpha,k,B)
    kmax=min(design.k,int(np.floor(alpha*(design.B+1)/2+1e-12)))
    if kmax<1: raise ValueError("B too small for nominal alpha")
    ks=np.arange(1,kmax+1)
    target=(370 if mode=="median" else 200) if target is None else target
    rates=np.empty((R,len(ks)))
    for i in range(R):
        fit=fit_profile(rvs(len(history),*params,rng=rng))
        bs=np.sort(statistic(rvs((design.B,n),*fit.params,rng=rng),"SA",fit.params))
        ref=np.sort(statistic(rvs((M,n),*params,rng=rng),"SA",fit.params))
        rates[i]=(np.searchsorted(ref,bs[ks-1],"left")+M-np.searchsorted(ref,bs[-ks],"right"))/M
        if progress: progress(i+1,R)
    with np.errstate(divide="ignore"): arls=1/rates
    # Inverted empirical CDF: no interpolation between infinities.
    idx=int(np.ceil((.5 if mode=="median" else 1-coverage)*R))-1
    quantiles=np.sort(arls,axis=0)[max(idx,0)]
    eligible=ks[quantiles>=target]
    selected=int(eligible[-1]) if len(eligible) else None
    if selected is None:
        return dict(feasible=False,fit=fitted,chart=None,diagnostics=quantiles.tolist(),ranks=ks.tolist())
    chart=build_chart(params,n,alpha,selected,design.B,rng=rng)
    return dict(feasible=True,fit=fitted,chart=chart,alpha_prime=chart.design.achieved,
                diagnostics=quantiles.tolist(),ranks=ks.tolist(),target=target,mode=mode)

def build_from_history(history,n=5,alpha=.0027,k=27,B=None,method="SA",u=.05,rng=None):
    """Unadjusted Phase I plug-in chart and the estimated parameters."""
    fit=fit_profile(history)
    return fit,build_chart(fit.params,n,alpha,k,B,method,u,rng)

def monitor(chart,subgroups):
    """Prospective statistics, percentile display and alarm indicators."""
    vals=statistic(subgroups,chart.method,chart.params,chart.percentile)
    if chart.method=="SA":
        quantiles=np.array([float(ppf(chart.percentile,t,*chart.params[1:])) for t in vals])
    else: quantiles=vals
    return dict(statistics=vals,percentiles=quantiles,signals=alarm(vals,chart))
