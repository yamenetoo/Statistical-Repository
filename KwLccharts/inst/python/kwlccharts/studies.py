"""Reproducible reviewer experiments; output counts, not fabricated manuscript results."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy import stats, special
from .core import fit_profile, rvs, ppf, cdf, fit_anchored_batch
from .charts import (rank_design,limits_from_statistics,statistic,performance,
                     calibrate_phase1,evaluate,binomial_ci,build_from_history,monitor)
MODELS=((1,1.5,1.5),(1.5,2,1),(2,.75,2))
METHODS=("SA","FR","Lindley","Weibull","SA-Weibull","Xbar")

def lindley_theta(x):
    m=np.mean(x,axis=-1)
    return 4/(m-1+np.sqrt((m-1)**2+8*m))

def weibull_fit(x,shape=None):
    lx=np.log(np.atleast_2d(x))
    if shape is None:
        lo=np.full(lx.shape[0],.02); hi=np.full_like(lo,1000.)
        centered=lx-lx.max(axis=-1,keepdims=True)
        for _ in range(45):
            k=(lo+hi)/2
            weights=special.softmax(k[:,None]*centered,axis=-1)
            score=1/k+lx.mean(axis=-1)-np.sum(weights*lx,axis=-1)
            lo=np.where(score>0,k,lo); hi=np.where(score>0,hi,k)
        shape=(lo+hi)/2
    else: shape=np.broadcast_to(shape,lx.shape[0])
    scale=np.exp((special.logsumexp(shape[:,None]*lx,axis=-1)-np.log(lx.shape[-1]))/shape)
    return shape,scale

def competitor(x,method,params,u=.05,weibull_shape=None):
    x=np.atleast_2d(x)
    if method in ("SA","FR"): return statistic(x,method,params,u)
    if method=="Lindley": return lindley_theta(x)
    if method=="Xbar": return x.mean(axis=-1)
    if method in ("Weibull","SA-Weibull"):
        k,s=weibull_fit(x,weibull_shape if method=="SA-Weibull" else None)
        return s*(-np.log1p(-u))**(1/k)
    raise ValueError(method)

def _limits(vals,design,method,params,u):
    return limits_from_statistics(vals,design,method,params,u)

def comparison(params,n,design,M,rng,history=None,shifts=(1,1.05,1.1,1.25,1.5,2),methods=METHODS,u=.05):
    """Known-model oracle vs shared Phase I, each competitor's own model.
    Xbar uses pooled-history nonparametric resampling, explicitly labeled.
    """
    true=tuple(params); estimated=history is not None
    fit=fit_profile(history) if estimated else None
    fitted=fit.params if fit else true
    if history is None:
        # Derive a common anchor for the Weibull statistic from a separate
        # large reference sample; oracle limits still use the true KwL law.
        anchor_sample=rvs(20000,*true,rng=rng)
    else: anchor_sample=np.asarray(history)
    wk,ws=(z[0] for z in weibull_fit(anchor_sample))
    lt=float(lindley_theta(anchor_sample))
    bootstrap_common=rvs((design.B,n),*fitted,rng=rng)
    limits={}
    for method in methods:
        if not estimated or method in ("SA","FR"):
            b=bootstrap_common; source="true_KwL" if not estimated else "fitted_KwL"
        elif method=="Lindley":
            b=rvs((design.B,n),lt,1,1,rng=rng); source="fitted_Lindley"
        elif method in ("Weibull","SA-Weibull"):
            b=ws*rng.weibull(wk,(design.B,n)); source="fitted_Weibull"
        else:
            b=rng.choice(history,(design.B,n),replace=True); source="empirical_Phase_I"
        vals=competitor(b,method,fitted,u,wk)
        limits[method]=(_limits(vals,design,method,fitted,u),source)
    rows=[]
    for delta in shifts:
        x=rvs((M,n),true[0]*delta,*true[1:],rng=rng)
        for method,(c,source) in limits.items():
            result=performance(competitor(x,method,fitted,u,wk),c)
            rows.append(dict(theta=true[0],a=true[1],b=true[2],n=n,
                             phase1=len(history) if estimated else 0,method=method,
                             design_source=source,delta=delta,B=design.B,k=design.k,
                             ties=c.ties,fit_boundary=fit.boundary if fit else False,**result))
    return rows

def weibull_comparison(shape,n,design,M,rng,shifts=(1,.67,.8,1.25,1.5,2),methods=METHODS):
    train=rng.weibull(shape,20000)
    params=fit_profile(train).params
    wk,ws=(z[0] for z in weibull_fit(train))
    oracle=rng.weibull(shape,(design.B,n)); limits={}
    for m in methods:
        oracle_wk=shape
        c=_limits(competitor(oracle,m,params,weibull_shape=oracle_wk),design,m,params,.05)
        limits[m]=c
    rows=[]
    for d in shifts:
        x=rng.weibull(shape,(M,n))/d
        for m,c in limits.items():
            rows.append(dict(shape=shape,n=n,method=m,delta=d,calibration="oracle_Weibull",
                             **performance(competitor(x,m,params,weibull_shape=shape),c)))
    # Practical model-based counterpart: each method's own fitted family.
    x=rng.weibull(shape,(M,n))
    for m in methods:
        if m in ("SA","FR"): b=rvs((design.B,n),*params,rng=rng)
        elif m=="Lindley": b=rvs((design.B,n),float(lindley_theta(train)),1,1,rng=rng)
        elif m in ("Weibull","SA-Weibull"): b=ws*rng.weibull(wk,(design.B,n))
        else: b=rng.choice(train,(design.B,n),replace=True)
        c=_limits(competitor(b,m,params,weibull_shape=wk),design,m,params,.05)
        rows.append(dict(shape=shape,n=n,method=m,delta=1,calibration="fitted_family",
                         **performance(competitor(x,m,params,weibull_shape=wk),c)))
    return rows

def guarantee_row(params,n,N,design,R,M,rng,mode="guaranteed"):
    hist=rvs(N,*params,rng=rng)
    cal=calibrate_phase1(hist,n,design.alpha,design.k,design.B,R,M,mode=mode,rng=rng)
    base=dict(theta=params[0],a=params[1],b=params[2],n=n,phase1=N,mode=mode,
              feasible=cal["feasible"],fit_boundary=cal["fit"].boundary)
    if not cal["feasible"]: return dict(**base,failed=True,uncertain=False,reason="no_attainable_rank")
    ev=evaluate(cal["chart"],params,n,M,rng)
    target=200 if mode=="guaranteed" else 370
    return dict(**base,alpha_prime=cal["alpha_prime"],failed=ev["p"]>1/target,
                uncertain=ev["p_lo"]<=1/target<=ev["p_hi"],reason="",**ev)

def guarantee_summary(rows):
    groups={}
    for r in rows: groups.setdefault((r["theta"],r["a"],r["b"],r["n"],r["phase1"],r["mode"]),[]).append(r)
    result=[]
    for key,rs in groups.items():
        total=len(rs); hits=sum(r["failed"] for r in rs); lo,hi=binomial_ci(hits,total)
        _,upper=binomial_ci(hits,total,one_sided=True)
        uncertain=sum(r["uncertain"] for r in rs)
        conservative=sum(r["failed"] or r["uncertain"] for r in rs)
        _,conservative_upper=binomial_ci(conservative,total,one_sided=True)
        result.append(dict(zip(("theta","a","b","n","phase1","mode"),key),replications=total,
                           failures=hits,rate=hits/total,ci_lo=lo,ci_hi=hi,upper95=upper,
                           uncertain=uncertain,conservative_upper95=conservative_upper,
                           infeasible=sum(not r["feasible"] for r in rs),
                           meets_empirical_target=conservative_upper<=.1 if key[-1]=="guaranteed" else None))
    return result

def gradual(params,n,design,M,rng,rate=.005,horizon=100,methods=("SA","FR","Lindley","Weibull","Xbar")):
    """Independent-subgroup time-varying hazard; restricted mean delay, not full ARL."""
    wk=weibull_fit(rvs(20000,*params,rng=rng))[0][0]
    boot=rvs((design.B,n),*params,rng=rng)
    lims={m:_limits(competitor(boot,m,params,weibull_shape=wk),design,m,params,.05) for m in methods}
    survive={m:1. for m in methods}; rmst={m:0. for m in methods}; rows=[]
    for t in range(1,horizon+1):
        x=rvs((M,n),params[0]*(1+rate)**t,*params[1:],rng=rng)
        for m,c in lims.items():
            p=performance(competitor(x,m,params,weibull_shape=wk),c)
            rmst[m]+=survive[m]
            survive[m]*=1-p["p"]
            rows.append(dict(theta=params[0],a=params[1],b=params[2],n=n,method=m,t=t,
                             drift_rate=rate,delta=(1+rate)**t,restricted_mean_delay=rmst[m],
                             detect_by_t=1-survive[m],survivor=survive[m],**p))
    return rows

def tax_diagnostics(values,rng=None,R=199,design=None,phase1=55,n=5):
    """Requires chronological observed monthly revenues; no example values invented."""
    x=np.array(values,float); rng=np.random.default_rng(rng)
    if x.ndim!=1 or len(x)<13 or not np.isfinite(x).all() or np.any(x<=0):
        raise ValueError("provide >=13 chronological positive revenues")
    fit=fit_profile(x); p=fit.params
    observed=stats.kstest(x,lambda v:cdf(v,*p)).statistic
    hits=0
    for _ in range(R):
        sim=rvs(len(x),*p,rng=rng); f=fit_profile(sim)
        hits+=stats.kstest(sim,lambda v:cdf(v,*f.params)).statistic>=observed
    y=x-x.mean()
    if np.dot(y,y)==0: raise ValueError("constant series")
    acf=[float(np.dot(y[:-j],y[j:])/np.dot(y,y)) for j in range(1,min(12,len(x)-1)+1)]
    h=len(acf)
    q=len(x)*(len(x)+2)*sum(r*r/(len(x)-j) for j,r in enumerate(acf,1))
    trend=stats.spearmanr(np.arange(len(x)),x)
    result=dict(N=len(x),theta=p[0],a=p[1],b=p[2],boundary=fit.boundary,
                KS=float(observed),KS_bootstrap_p=(hits+1)/(R+1),KS_bootstrap_reps=R,
                ACF=acf,Ljung_Box_Q=q,Ljung_Box_p=float(stats.chi2.sf(q,h)),
                trend_r=float(trend.statistic),trend_p=float(trend.pvalue),
                warning="Short series; failure to reject does not establish independence. KS bootstrap assumes iid.")
    if design is not None:
        if phase1< n or phase1>len(x) or phase1%n: raise ValueError("Phase I size must be divisible by n and not exceed data")
        historical=x[:phase1]
        f,c=build_from_history(historical,n,design.alpha,design.k,design.B,rng=rng)
        monitoring=monitor(c,historical.reshape(-1,n))
        complete=(len(x)-phase1)//n*n
        prospective=monitor(c,x[phase1:phase1+complete].reshape(-1,n)) if complete else None
        result["retrospective"]={"phase1":phase1,"subgroup_size":n,"fit":list(f.params),
            "LCL":c.displayed[0],"UCL":c.displayed[1],"signals":monitoring["signals"].tolist(),
            "percentiles":monitoring["percentiles"].tolist(),
            "complete_Phase_II_groups":complete//n,"unused_tail":len(x)-phase1-complete,
            "Phase_II_signals":prospective["signals"].tolist() if prospective else [],
            "interpretation":"Retrospective plug-in demonstration, not prospective guarantee evidence."}
    return result

def write_rows(path,rows):
    if not rows: return
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for row in rows for k in row))
    temp=path.with_suffix(".tmp")
    with temp.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    temp.replace(path)

def rank_audit(params,n,design,M,rng,MC=20,method="SA"):
    """E2: independent reference for every random chart and the averaged band.
    Averages on the statistic scale are NOT certified by the rank theorem.
    """
    charts=[]
    for j in range(MC):
        bs=statistic(rvs((design.B,n),*params,rng=rng),method,params)
        c=_limits(bs,design,method,params,.05)
        ref=statistic(rvs((M,n),*params,rng=rng),method,params)
        charts.append((c,performance(ref,c)))
    from dataclasses import replace
    avg=replace(charts[0][0],lower=float(np.mean([c.lower for c,_ in charts])),
                upper=float(np.mean([c.upper for c,_ in charts])),
                ties=any(c.ties for c,_ in charts))
    ref=statistic(rvs((M,n),*params,rng=rng),method,params)
    rows=[dict(n=n,method=method,replicate=j,B=design.B,k=design.k,lower=c.lower,
               upper=c.upper,theoretical_rank_probability=design.achieved,ties=c.ties,**ev)
          for j,(c,ev) in enumerate(charts)]
    rows.append(dict(n=n,method=method,replicate="mean_limits",B=design.B,k=design.k,
                     lower=avg.lower,upper=avg.upper,theoretical_rank_probability=None,
                     ties=avg.ties,**performance(ref,avg)))
    return rows

def summarize_estimated(rows):
    groups={}
    for r in rows:
        key=tuple(r[k] for k in ("theta","a","b","n","phase1","method","delta","design_source"))
        groups.setdefault(key,[]).append(r)
    results=[]
    for key,rs in groups.items():
        p=np.array([r["p"] for r in rs]); a=np.array([r["arl"] for r in rs])
        results.append(dict(zip(("theta","a","b","n","phase1","method","delta","design_source"),key),
            replications=len(rs),mean_conditional_p=float(p.mean()),reciprocal_mean_p=1/p.mean() if p.mean() else np.inf,
            median_conditional_ARL=float(np.sort(a)[(len(a)-1)//2]),
            fraction_zero_alarms=float(np.mean(p==0)),fraction_ARL_below_200=float(np.mean(p>.005))))
    return results
