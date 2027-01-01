"""Reviewer research runner: independent tasks, bounded memory, restartable audit.

No guarantee or publication claim is made by completing a run.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import numpy as np
from scipy import stats, optimize
from dataclasses import replace
from . import core, charts, studies, fast_profile_v12

VERSION = "1.2-research"
MODELS = studies.MODELS
FAST = ("SA","Lindley","Weibull","SA-Weibull","Xbar")
ALL = studies.METHODS
STAGES = ("rank","known","estimated","guarantee","weibull","drift","fr","tax")
SHIFTS = (.5,.67,.8,.9,.95,1.,1.05,1.10,1.25,1.5,2.)

def rng(seed,*keys):
    h = hashlib.sha256(json.dumps(keys,sort_keys=True).encode()).digest()
    return np.random.default_rng(np.random.SeedSequence([seed,*np.frombuffer(h[:16],dtype="<u4").tolist()]))

def digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":")).encode()).hexdigest()

def native(x):
    if isinstance(x,np.generic): return x.item()
    raise TypeError(type(x))

def atomic(path,obj):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+f".{os.getpid()}.tmp")
    with tmp.open("w",encoding="utf-8") as f:
        json.dump(obj,f,default=native)
        f.flush(); os.fsync(f.fileno())
    tmp.replace(path)

def read(path):
    return json.loads(Path(path).read_text())

def fast_sa(x,a,b,bounds=core.BOUNDS,iterations=40):
    """Same bounded golden-section objective; reuse one likelihood per iteration.
    Boundary candidates are still evaluated. Validate numerical equivalence first.
    """
    core._params(1,a,b)
    x=np.atleast_2d(core._sample(x))
    low,high=map(float,bounds)
    if not 0<low<high: raise ValueError("invalid bounds")
    l=np.full(x.shape[:-1],np.log(low)); h=np.full_like(l,np.log(high))
    g=(np.sqrt(5)-1)/2
    def ll(z):
        lg,lt,logg=core._parts(x,np.exp(z)[...,None],a)
        return np.sum(logg+(a-1)*lg+(b-1)*lt,axis=-1)
    c=h-g*(h-l); d=l+g*(h-l)
    fc,fd=ll(c),ll(d)
    for _ in range(iterations):
        left=fc>fd
        l=np.where(left,l,c); h=np.where(left,d,h)
        new=np.where(left,h-g*(h-l),l+g*(h-l))
        fn=ll(new)
        c,d=np.where(left,new,d),np.where(left,c,new)
        fc,fd=np.where(left,fn,fd),np.where(left,fc,fn)
    mid=(l+h)/2
    candidates=np.stack([mid,np.full_like(mid,np.log(low)),np.full_like(mid,np.log(high))])
    values=np.stack([ll(c) for c in candidates])
    return np.exp(np.take_along_axis(candidates,np.argmax(values,axis=0)[None,...],axis=0)[0])

def numerical_check():
    errors=[]; times=[]
    for i,p in enumerate((*MODELS,(.818,33.24,.165),(1.,1.,1.))):
        x=core.rvs((300,5),*p,rng=rng(18584,"check",i))
        t=time.perf_counter(); old=core.fit_anchored_batch(x,*p[1:]); t0=time.perf_counter()-t
        t=time.perf_counter(); new=fast_sa(x,*p[1:]); t1=time.perf_counter()-t
        err=float(np.max(np.abs(np.log(old)-np.log(new))))
        # Near-flat objective or boundary ties may change estimates. Fail closed.
        if not np.all(np.isfinite(new)) or err>2e-5:
            raise RuntimeError(f"SA equivalence failed for {p}: {err}")
        errors.append(err); times.append((t0,t1))
    return {"max_log_theta_error":max(errors),"reference_seconds":sum(t[0] for t in times),
            "cached_seconds":sum(t[1] for t in times),"tested_models":5,"subgroups_per_model":300}

def use_fast():
    # Keep package's public API unchanged; opt in only inside this runner.
    charts.fit_anchored_batch=fast_sa
    core.fit_profile=fast_profile_v12.fit_profile
    charts.fit_profile=fast_profile_v12.fit_profile
    studies.fit_profile=fast_profile_v12.fit_profile

def stat(x,method,p,wk,u=.05):
    if method=="SA": return fast_sa(x,*p[1:])
    return studies.competitor(x,method,p,u,wk)

def batches(M,chunk):
    for start in range(0,M,chunk): yield min(chunk,M-start)

def count_eval(generate,methods,limits,p,wk,M,chunk):
    hits={m:0 for m in methods}
    for size in batches(M,chunk):
        x=generate(size)
        for m in methods:
            hits[m]+=int(charts.alarm(stat(x,m,p,wk),limits[m]).sum())
    return {m:metrics(h,M) for m,h in hits.items()}

def metrics(h,M):
    lo,hi=charts.binomial_ci(h,M); p=h/M
    return dict(hits=int(h),trials=int(M),p=p,p_lo=lo,p_hi=hi,
                arl=1/p if p else math.inf,arl_lo=1/hi,arl_hi=1/lo if lo else math.inf,
                mcse=math.sqrt(p*(1-p)/M))

def cfg(profile,overrides):
    smoke=profile=="smoke"; pilot=profile=="benchmark"
    c=dict(version=VERSION,profile=profile,seed=18584,alpha=.1 if smoke else .0027,
           k=5 if smoke or pilot else 27,B=99 if smoke else 3703 if pilot else 19999,
           M=300 if smoke else 10000 if pilot else 200000,
           inner_M=300 if smoke else 5000 if pilot else 20000,
           R=3 if smoke else 10 if pilot else 200,
           reps=1 if smoke else 2 if pilot else 1000,
           comparison_reps=1 if smoke else 2 if pilot else 100,
           fr_reps=1 if smoke else 1 if pilot else 30,
           fr_M=300 if smoke else 2000 if pilot else 20000,
           fr_B=99 if smoke else 3703,fr_k=5,
           chunk=20000,models=[list(p) for p in (MODELS[:1] if smoke or pilot else MODELS)],
           ns=[5] if smoke or pilot else [5,10],
           sizes=[55,250] if smoke or pilot else [55,125,250,500,1000],
           shifts=[1,1.05,1.10,2] if smoke else list(SHIFTS),
           rates=[.005] if smoke or pilot else [.001,.005,.01,.02],
           horizon=3 if smoke else 10 if pilot else 200,
           drift_block=5 if smoke or pilot else 10,
           rank_MC=2 if smoke else 3 if pilot else 20,
           tax_R=3 if smoke else 49 if pilot else 999,
           coverage=.9,calibration_coverage=.9,certificate_error=.05)
    if set(overrides)-set(c): raise ValueError("unknown override")
    c.update(overrides)
    for k in ("B","k","M","inner_M","R","reps","comparison_reps","fr_reps","fr_M","fr_B","fr_k","chunk","horizon","drift_block","rank_MC","tax_R"):
        if not isinstance(c[k],int) or c[k]<1: raise ValueError(f"{k} must be positive integer")
    for B,k in ((c["B"],c["k"]),(c["fr_B"],c["fr_k"])):
        d=charts.rank_design(c["alpha"],k,B)
        if d.achieved>c["alpha"]+1e-6: raise ValueError("rank probability above nominal (beyond rounding tolerance)")
    if not 0<c["coverage"]<1 or not 0<c["calibration_coverage"]<1 or not 0<c["certificate_error"]<1: raise ValueError("invalid coverage")
    return c

def tasks(c,stage):
    for mi,p in enumerate(c["models"]):
        for n in c["ns"]:
            if stage=="known":
                yield ["known",mi,n]
            if stage in ("estimated","guarantee"):
                nr=c["reps"] if stage=="guarantee" else c["comparison_reps"]
                for N in c["sizes"]:
                    for i in range(nr): yield [stage,mi,n,N,i]
            if stage=="fr":
                yield ["fr_known",mi,n]
                for N in c["sizes"]:
                    for i in range(c["fr_reps"]): yield ["fr_estimated",mi,n,N,i]
            if stage=="drift":
                for ri,rate in enumerate(c["rates"]):
                    for start in range(1,c["horizon"]+1,c["drift_block"]):
                        yield ["drift",mi,n,ri,start]
    if stage in ("rank","fr"):
        kind="fr_rank" if stage=="fr" else "rank"
        method="FR" if stage=="fr" else "SA"
        scenarios=[(0,n) for n in (4,5,6)]
        if len(c["models"])>1: scenarios.append((1,5))
        for mi,n in scenarios:
            for u in (.05,.10): yield [kind,mi,n,method,u]
        if stage=="fr":
            for j in range(2): yield ["fr_weibull",j]
    if stage=="weibull":
        for j in range(2): yield ["weibull",j]
    if stage=="tax": yield ["tax",0]

def task_id(t): return "_".join(map(str,t))

def target_path(root,t):
    # Avoid very large flat Drive directories.
    return root/"tasks"/("_".join(map(str,t[:-1])) if len(t)>2 else t[0])/(task_id(t)+".json")

def design(c,fr=False):
    return charts.rank_design(c["alpha"],c["fr_k"] if fr else c["k"],c["fr_B"] if fr else c["B"])

def comparison(c,t):
    kind,mi,n=t[:3]; p=tuple(c["models"][mi]); estimated=len(t)==5
    N,i=t[3:] if estimated else (0,0)
    fr=kind.startswith("fr_")
    methods=ALL if fr else FAST
    d=design(c,fr); M=c["fr_M"] if fr else c["M"]
    # Same history across methods and across stages. Distinct independent streams
    # for calibration and evaluation; FR tier has its own common B/M.
    key=(mi,n,N,i)
    h=core.rvs(N,*p,rng=rng(c["seed"],"history",*key)) if estimated else core.rvs(20000,*p,rng=rng(c["seed"],"anchor",mi,n))
    fit=core.fit_profile(h) if estimated else None
    fitted=fit.params if fit else p
    wk,ws=(z[0] for z in studies.weibull_fit(h))
    lt=float(studies.lindley_theta(h)); limits={}; sources={}
    common=core.rvs((d.B,n),*fitted,rng=rng(c["seed"],"boot_common",*key))
    for m in methods:
        gen=rng(c["seed"],"boot",m,*key)
        if not estimated or m in ("SA","FR"):
            b=common; source="fitted_KwL" if estimated else "true_KwL"
        elif m=="Lindley":
            b=core.rvs((d.B,n),lt,1,1,rng=gen); source="fitted_Lindley"
        elif m in ("Weibull","SA-Weibull"):
            b=ws*gen.weibull(wk,(d.B,n)); source="fitted_Weibull"
        else:
            b=gen.choice(h,(d.B,n),replace=True); source="empirical_Phase_I"
        limits[m]=charts.limits_from_statistics(stat(b,m,fitted,wk),d,m,fitted,.05)
        sources[m]=source
    rows=[]
    for delta in c["shifts"]:
        gen=rng(c["seed"],"evaluation",*key,float(delta),fr)
        ev=count_eval(lambda z:core.rvs((z,n),p[0]*delta,*p[1:],rng=gen),methods,limits,fitted,wk,M,c["chunk"])
        for m in methods:
            rows.append(dict(theta=p[0],a=p[1],b=p[2],n=n,phase1=N,replicate=i,
                method=m,design_source=sources[m],delta=delta,B=d.B,k=d.k,lower=limits[m].lower,
                upper=limits[m].upper,ties=limits[m].ties,fit_boundary=fit.boundary if fit else False,**ev[m]))
    return rows

def guarantee(c,t):
    _,mi,n,N,i=t; p=tuple(c["models"][mi]); d=design(c)
    h=core.rvs(N,*p,rng=rng(c["seed"],"guarantee_history",mi,n,N,i))
    fit=core.fit_profile(h); fitted=fit.params
    kmax=min(d.k,int(np.floor(d.alpha*(d.B+1)/2+1e-12)))
    if kmax<1: raise ValueError("no attainable rank: increase B")
    ks=np.arange(1,kmax+1)
    rates=np.empty((c["R"],kmax))
    # Paired modes: compute all ranks once, not once per mode.
    for j in range(c["R"]):
        g=rng(c["seed"],"inner",mi,n,N,i,j)
        f=core.fit_profile(core.rvs(N,*fitted,rng=g)).params
        boot=np.sort(fast_sa(core.rvs((d.B,n),*f,rng=g),*f[1:]))
        lo,hi=boot[ks-1],boot[-ks]
        counts=np.zeros(kmax,dtype=np.int64)
        for z in batches(c["inner_M"],c["chunk"]):
            ref=np.sort(fast_sa(core.rvs((z,n),*fitted,rng=g),*f[1:]))
            counts+=np.searchsorted(ref,lo,"left")+z-np.searchsorted(ref,hi,"right")
        rates[j]=counts/c["inner_M"]
    with np.errstate(divide="ignore"): arls=1/rates
    selected={"unadjusted":d.k}
    for mode,q,target in (("median",.5,370),("guaranteed",1-c["calibration_coverage"],200)):
        idx=max(0,int(np.ceil(q*c["R"]-1e-12))-1)
        eligible=ks[np.sort(arls,axis=0)[idx]>=target]
        selected[mode]=int(eligible[-1]) if len(eligible) else None
    # Final chart draw independent of nested simulations; same draw for modes.
    boot=fast_sa(core.rvs((d.B,n),*fitted,rng=rng(c["seed"],"final_boot",mi,n,N,i)),*fitted[1:])
    lims={m:charts.limits_from_statistics(boot,charts.rank_design(d.alpha,k,d.B),"SA",fitted,.05)
          for m,k in selected.items() if k is not None}
    ev={}
    if lims:
        g=rng(c["seed"],"outer_eval",mi,n,N,i)
        hits={m:0 for m in lims}
        for z in batches(c["M"],c["chunk"]):
            v=fast_sa(core.rvs((z,n),*p,rng=g),*fitted[1:])
            for m,L in lims.items(): hits[m]+=int(charts.alarm(v,L).sum())
        ev={m:metrics(h,c["M"]) for m,h in hits.items()}
    rows=[]
    # Allocate half the error to all M-evaluation intervals in this scenario;
    # half to an outer binomial bound. Bonferroni across the planned histories.
    eps=c["certificate_error"]/(2*c["reps"])
    for mode,k in selected.items():
        target=200  # Table 9 compares P(CARL < 200) for ALL designs.
        row=dict(theta=p[0],a=p[1],b=p[2],n=n,phase1=N,replicate=i,mode=mode,
                 feasible=k is not None,fit_boundary=fit.boundary,R=c["R"],inner_M=c["inner_M"],B=d.B,
                 calibration_target=370 if mode=="median" else 200 if mode=="guaranteed" else None)
        if k is None:
            row.update(failed=True,uncertain=False,screen_fail=True,reason="no_attainable_rank")
        else:
            e=ev[mode]; upper=1. if e["hits"]==e["trials"] else float(stats.beta.ppf(1-eps,e["hits"]+1,e["trials"]-e["hits"]))
            row.update(e,selected_k=k,alpha_prime=2*k/(d.B+1),failed=e["p"]>1/target,
                       uncertain=e["p_lo"]<=1/target<=e["p_hi"],screen_fail=upper>1/target,
                       individual_upper=upper,individual_error=eps,reason="",ties=lims[mode].ties)
        rows.append(row)
    return rows

def drift(c,t):
    _,mi,n,ri,start=t; p=tuple(c["models"][mi]); rate=c["rates"][ri]; d=design(c)
    g=rng(c["seed"],"drift_chart",mi,n,ri)
    wk=studies.weibull_fit(core.rvs(20000,*p,rng=g))[0][0]
    boot=core.rvs((d.B,n),*p,rng=g)
    limits={m:charts.limits_from_statistics(stat(boot,m,p,wk),d,m,p,.05) for m in FAST}
    rows=[]
    for j in range(start,min(c["horizon"]+1,start+c["drift_block"])):
        delta=(1+rate)**j
        g=rng(c["seed"],"drift_eval",mi,n,ri,j)
        ev=count_eval(lambda z:core.rvs((z,n),p[0]*delta,*p[1:],rng=g),FAST,limits,p,wk,c["M"],c["chunk"])
        for m in FAST:
            rows.append(dict(theta=p[0],a=p[1],b=p[2],n=n,method=m,t=j,drift_rate=rate,delta=delta,**ev[m]))
    return rows

def rank_percentile(c,t):
    """Table 3-style percentile-scale average, independent references per chart.
    Each FR/SA scenario is a restartable task. Rank identity applies only to
    single charts under continuous statistics and identical generating law.
    """
    kind,mi,n,method,u=t
    fr=kind=="fr_rank"; p=tuple(c["models"][mi]); d=design(c,fr)
    M=c["fr_M"] if fr else c["M"]
    # SA uses identical random samples for both percentiles.
    key=(mi,n,method) if method=="SA" else (mi,n,method,u)
    def statistic(x):
        return fast_sa(x,*p[1:]) if method=="SA" else charts.statistic(x,"FR",p,u)
    def evaluate(L,key2):
        g=rng(c["seed"],"rank_reference",*key,key2)
        hits=0
        for z in batches(M,c["chunk"]):
            hits+=int(charts.alarm(statistic(core.rvs((z,n),*p,rng=g)),L).sum())
        return metrics(hits,M)
    rows=[]; lcl=[]; ucl=[]; last=None
    for i in range(c["rank_MC"]):
        g=rng(c["seed"],"rank_boot",*key,i)
        v=statistic(core.rvs((d.B,n),*p,rng=g))
        L=charts.limits_from_statistics(v,d,method,p,u); last=L
        ql,qu=L.displayed
        lcl.append(ql); ucl.append(qu)
        rows.append(dict(theta=p[0],a=p[1],b=p[2],n=n,u=u,method=method,replicate=i,
                         B=d.B,k=d.k,lower=L.lower,upper=L.upper,LCL=ql,UCL=qu,
                         theoretical_rank_probability=d.achieved,ties=L.ties,**evaluate(L,i)))
    ql,qu=float(np.mean(lcl)),float(np.mean(ucl))
    if method=="SA":
        def invert(q):
            lo,hi=core.BOUNDS
            fun=lambda th:float(core.cdf(q,th,*p[1:]))-u
            if fun(lo)>=0: return lo
            if fun(hi)<=0: return hi
            return float(optimize.brentq(fun,lo,hi,xtol=1e-12))
        lower,upper=invert(qu),invert(ql)
    else:
        lower,upper=ql,qu
    meanL=replace(last,lower=lower,upper=upper,ties=any(r["ties"] for r in rows))
    rows.append(dict(theta=p[0],a=p[1],b=p[2],n=n,u=u,method=method,replicate="mean_limits",
                     B=d.B,k=d.k,lower=lower,upper=upper,LCL=ql,UCL=qu,
                     SDLCL=float(np.std(lcl,ddof=1)) if len(lcl)>1 else None,
                     SDUCL=float(np.std(ucl,ddof=1)) if len(ucl)>1 else None,
                     average_scale="percentile",theoretical_rank_probability=None,
                     ties=meanL.ties,**evaluate(meanL,"mean_limits")))
    return rows

def resolution_theory():
    """Table 4 rank-law reference, not a simulation of KwL/FR/SA."""
    rows=[]
    for B,kL,kU in ((300,1,1),(1000,1,2),(2000,2,3),(5000,6,7),(10000,13,14),(19999,27,27),(74073,100,100)):
        s=kL+kU
        rows.append(dict(B=B,k_L=kL,k_U=kU,expected_p=s/(B+1),
                         reciprocal_expected_p=(B+1)/s,expected_conditional_ARL=B/(s-1),
                         beta_shape1=s,beta_shape2=B+1-s,
                         assumption="iid continuous statistics; one random chart"))
    return rows

def execute(c,t,tax_path):
    use_fast(); started=time.perf_counter()
    kind=t[0]; g=rng(c["seed"],"task",*t)
    if kind in ("known","estimated","fr_known","fr_estimated"): rows=comparison(c,t)
    elif kind=="guarantee": rows=guarantee(c,t)
    elif kind=="drift": rows=drift(c,t)
    elif kind in ("rank","fr_rank"):
        rows=rank_percentile(c,t)
    elif kind in ("weibull","fr_weibull"):
        fr=kind=="fr_weibull"
        rows=studies.weibull_comparison((1.5,.8)[t[1]],5,design(c,fr),c["fr_M"] if fr else c["M"],g,shifts=c["shifts"],methods=ALL if fr else FAST)
        for row in rows: row.update(B=design(c,fr).B,k=design(c,fr).k)
    elif kind=="tax":
        with open(tax_path,newline="") as f: values=[float(r["revenue"]) for r in csv.DictReader(f)]
        if len(values)!=59: raise ValueError("expected 59 original observations")
        rows=[studies.tax_diagnostics(values,g,c["tax_R"],design(c))]
    else: raise ValueError(kind)
    return {"task":t,"rows":rows,"seconds":time.perf_counter()-started}

def expected_rows(c,t):
    k=t[0]
    if k in ("known","estimated"): return len(FAST)*len(c["shifts"])
    if k in ("fr_known","fr_estimated"): return len(ALL)*len(c["shifts"])
    if k=="guarantee": return 3
    if k=="drift": return len(FAST)*min(c["drift_block"],c["horizon"]-t[-1]+1)
    if k in ("rank","fr_rank"): return c["rank_MC"]+1
    if k in ("weibull","fr_weibull"): return len(ALL if k=="fr_weibull" else FAST)*(len(c["shifts"])+1)
    if k=="tax": return 1
    raise ValueError(k)

def valid(root,c,t,runhash):
    try:
        x=read(target_path(root,t))
        if x["runhash"]!=runhash or x["task"]!=t or len(x["rows"])!=expected_rows(c,t): return False
        for r in x["rows"]:
            if r.get("task_kind")!=t[0]: return False
            if "hits" in r:
                h,m=r["hits"],r["trials"]
                if not isinstance(h,int) or not isinstance(m,int) or not 0<=h<=m or m<1: return False
                if not math.isclose(r["p"],h/m,rel_tol=1e-12,abs_tol=1e-15): return False
        return True
    except (OSError,ValueError,KeyError,TypeError): return False

def run(root,c,stage,runhash,workers,shard,shards,max_tasks,tax_path,task_kind=None):
    plan=[t for j,t in enumerate(tasks(c,stage)) if j%shards==shard and (task_kind is None or t[0]==task_kind)]
    missing=[t for t in plan if not valid(root,c,t,runhash)]
    print(f"{stage} shard {shard}/{shards}: {len(plan)-len(missing)}/{len(plan)} valid; {len(missing)} pending",flush=True)
    todo=missing[:max_tasks] if max_tasks else missing
    if not todo: return
    def save(t,result):
        if result["task"]!=t or len(result["rows"])!=expected_rows(c,t): raise RuntimeError("invalid task result")
        result["runhash"]=runhash
        for row in result["rows"]: row["task_kind"]=t[0]
        atomic(target_path(root,t),result)
        print(f"saved {task_id(t)} ({result['seconds']:.2f}s)",flush=True)
    failures=[]
    def fail(t,e):
        failures.append(task_id(t))
        atomic(root/"errors"/(task_id(t)+".json"),{"task":t,"error":repr(e),"runhash":runhash})
        print(f"FAILED {task_id(t)}: {e}",flush=True)
    if workers==1:
        for t in todo:
            try: save(t,execute(c,t,tax_path))
            except Exception as e: fail(t,e)
    else:
        # Bounded submission; at most 2*workers tasks are in flight.
        it=iter(todo)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            pending={}
            def add():
                try: t=next(it)
                except StopIteration: return
                pending[pool.submit(execute,c,t,tax_path)]=t
            for _ in range(min(len(todo),2*workers)): add()
            while pending:
                done,_=wait(pending,return_when=FIRST_COMPLETED)
                for f in done:
                    t=pending.pop(f)
                    try: save(t,f.result())
                    except Exception as e: fail(t,e)
                    add()
    remaining=sum(not valid(root,c,t,runhash) for t in plan)
    print(f"{stage}: {remaining} pending in this shard; failed tasks are retried on rerun.",flush=True)
    if failures: raise RuntimeError(f"{len(failures)} tasks failed; inspect errors/ and rerun.")

def outer_summary(rows,c):
    groups={}
    for r in rows:
        key=tuple(r[k] for k in ("theta","a","b","n","phase1","mode"))
        groups.setdefault(key,[]).append(r)
    out=[]
    for key,rs in groups.items():
        N=len(rs); fail=sum(r["failed"] for r in rs); screened=sum(r["screen_fail"] for r in rs)
        upper=1. if screened==N else float(stats.beta.ppf(1-c["certificate_error"]/2,screened+1,N-screened))
        lo,hi=charts.binomial_ci(fail,N)
        # Fixed planned replicate count; no optional stopping certification.
        usable=sorted(r["arl"] for r in rs if r["feasible"])
        med=usable[(len(usable)-1)//2] if usable else None
        full=N==c["reps"]; cert=full and key[-1]=="guaranteed" and upper<=1-c["coverage"] and c["profile"]=="research"
        out.append(dict(zip(("theta","a","b","n","phase1","mode"),key),replications=N,
                        planned=c["reps"],failures=fail,rate=fail/N,ci_lo=lo,ci_hi=hi,
                        screened_failures=screened,upper_with_MC=upper,infeasible=sum(not r["feasible"] for r in rs),
                        ambiguous=sum(r["uncertain"] for r in rs),median_CARL_feasible=med,scenario_complete=full,
                        meets_per_scenario_bound=cert))
    return out

def audit(root,c,runhash,stage_list):
    report={}
    if "rank" in stage_list: studies.write_rows(root/"merged"/"rank_resolution_theory.csv",resolution_theory())
    for stage in stage_list:
        plan=list(tasks(c,stage)); good=[t for t in plan if valid(root,c,t,runhash)]
        good_ids={task_id(t) for t in good}
        missing=[task_id(t) for t in plan if task_id(t) not in good_ids]
        report[stage]={"planned":len(plan),"complete":len(good),"missing":missing}
        if not good: continue
        if stage=="tax":
            atomic(root/"merged"/"tax.json",read(target_path(root,good[0]))["rows"][0]); continue
        if stage=="drift":
            rows=[r for t in good for r in read(target_path(root,t))["rows"]]
            groups={}
            for r in rows:
                key=tuple(r[k] for k in ("theta","a","b","n","method","drift_rate"))
                groups.setdefault(key,[]).append(r)
            for rs in groups.values():
                surv=1.; rmst=0.; expected=1; contiguous=True
                for r in sorted(rs,key=lambda r:r["t"]):
                    contiguous=contiguous and r["t"]==expected
                    if contiguous:
                        rmst+=surv; surv*=1-r["p"]
                        r.update(survivor=surv,detect_by_t=1-surv,restricted_mean_delay=rmst)
                    else: r.update(survivor=None,detect_by_t=None,restricted_mean_delay=None)
                    expected=r["t"]+1
            studies.write_rows(root/"merged"/"drift.csv",rows); continue
        # Stream raw rows to avoid keeping all estimated comparison records in memory.
        fields={}; summary_rows=[]; paired={}; moments={}
        for t in good:
            block=read(target_path(root,t))["rows"]
            for r in block:
                for k in r: fields[k]=None
                if stage=="guarantee": summary_rows.append(r)
            if t[0] in ("estimated","fr_estimated"):
                sa={r["delta"]:r["p"] for r in block if r["method"]=="SA"}
                for r in block:
                    key=tuple(r[k] for k in ("theta","a","b","n","phase1","method","delta","design_source"))
                    v=moments.setdefault(key,[0,0.,0.,0,0])
                    p=r["p"]; v[0]+=1; v[1]+=p; v[2]+=p*p; v[3]+=int(p==0); v[4]+=int(p>.005)
                    if r["method"]!="SA":
                        z=p-sa[r["delta"]]; q=paired.setdefault(key,[0,0.,0.]); q[0]+=1; q[1]+=z; q[2]+=z*z
        p=root/"merged"/(stage+".csv"); p.parent.mkdir(parents=True,exist_ok=True); tmp=p.with_suffix(".tmp")
        with tmp.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(fields)); w.writeheader()
            for t in good: w.writerows(read(target_path(root,t))["rows"])
        tmp.replace(p)
        if stage=="guarantee": studies.write_rows(root/"merged"/"guarantee_summary.csv",outer_summary(summary_rows,c))
        if moments:
            summary=[]
            for key,(n,total,ss,zero,bad) in moments.items():
                mean=total/n
                se=math.sqrt(max(0.,ss-total*total/n)/(n-1)/n) if n>1 else math.nan
                z=stats.t.ppf(.975,n-1) if n>1 else math.nan
                row=dict(zip(("theta","a","b","n","phase1","method","delta","design_source"),key),
                         replications=n,mean_p=mean,mean_p_lo=max(0.,mean-z*se) if n>1 else None,
                         mean_p_hi=min(1.,mean+z*se) if n>1 else None,reciprocal_mean_p=1/mean if mean else math.inf,
                         zero_alarm_fraction=zero/n,arl_below_200_fraction=bad/n)
                if key in paired:
                    m,a,b=paired[key]; d=a/m; sd=math.sqrt(max(0.,b-a*a/m)/(m-1)/m) if m>1 else math.nan
                    q=stats.t.ppf(.975,m-1) if m>1 else math.nan
                    row.update(p_difference_vs_SA=d,paired_ci_lo=d-q*sd if m>1 else None,paired_ci_hi=d+q*sd if m>1 else None)
                summary.append(row)
            studies.write_rows(root/"merged"/(stage+"_summary.csv"),summary)
    atomic(root/"audit.json",{"runhash":runhash,"profile":c["profile"],"publication_ready":False,
                               "all_selected_complete":all(x["complete"]==x["planned"] for x in report.values()),"stages":report})
    for s,r in report.items(): print(f"{s}: {r['complete']}/{r['planned']}",flush=True)

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("stage",choices=(*STAGES,"audit","check","profile_check"))
    a.add_argument("--root",type=Path,required=True)
    a.add_argument("--profile",choices=("smoke","benchmark","research"),default="benchmark")
    a.add_argument("--source",required=True)
    a.add_argument("--overrides",default="{}")
    a.add_argument("--workers",type=int,default=1); a.add_argument("--shard",type=int,default=0)
    a.add_argument("--shards",type=int,default=1); a.add_argument("--max-tasks",type=int,default=0)
    a.add_argument("--tax-csv",type=Path)
    a.add_argument("--task-kind",choices=("fr_known","fr_estimated","fr_rank","fr_weibull"))
    a.add_argument("--audit-stages",nargs="+",choices=STAGES,default=list(STAGES))
    args=a.parse_args()
    if args.workers<1 or not 0<=args.shard<args.shards or args.max_tasks<0: a.error("invalid worker settings")
    c=cfg(args.profile,json.loads(args.overrides))
    # Hash the actual runner and source revision so incompatible results cannot mix.
    sourcehash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    taxhash=hashlib.sha256(args.tax_csv.read_bytes()).hexdigest() if args.tax_csv and args.tax_csv.is_file() else None
    enginehash=hashlib.sha256(Path(fast_profile_v12.__file__).read_bytes()).hexdigest()
    ident=dict(config=c,source=args.source,runner_sha256=sourcehash,engine_sha256=enginehash,tax_sha256=taxhash)
    runhash=digest(ident)
    root=args.root/args.profile/runhash[:16]; root.mkdir(parents=True,exist_ok=True)
    print("Output:",root,flush=True)
    if (root/"config.json").exists() and digest(read(root/"config.json"))!=runhash: raise RuntimeError("configuration mismatch")
    atomic(root/"config.json",ident)
    if args.stage=="check":
        result=numerical_check(); atomic(root/"numerical_check.json",result); print(result); return
    if args.stage=="profile_check":
        result=fast_profile_v12.validate(); result["engine_sha256"]=enginehash
        atomic(root/"profile_validation.json",result); print(json.dumps(result,indent=2),flush=True)
        if not result["passed"]: raise RuntimeError("Analytical FR validation failed. Do not run research; inspect profile_validation.json.")
        return
    if args.stage=="audit":
        audit(root,c,runhash,args.audit_stages); return
    gate=root/"profile_validation.json"
    if not gate.is_file(): raise RuntimeError("Run profile_check for this configuration before any experiments.")
    validation=read(gate)
    if validation.get("engine_sha256")!=enginehash or not validation.get("passed"):
        raise RuntimeError("FR validation not passed for this engine.")
    if args.stage=="tax" and taxhash is None: a.error("original --tax-csv is required")
    result=numerical_check(); atomic(root/"numerical_check.json",result)
    run(root,c,args.stage,runhash,args.workers,args.shard,args.shards,args.max_tasks,args.tax_csv,args.task_kind)

if __name__=="__main__": main()
