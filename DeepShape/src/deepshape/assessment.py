"""Approximate bounded-domain search: scores are not certified novelty claims."""
import numpy as np
from scipy.optimize import minimize, least_squares
from .geometry import grid,shape,robust_distance,cdf_grid_distance,validate

class Engine:
    def __init__(self,refs,k=199,bank_size=48,seed=42,*,model=None,top_k=5,shortlist_only=False):
        self.refs=list(refs); self.u=grid(k); self.k=k; self.seed=seed
        if top_k<1: raise ValueError("top_k must be positive")
        if model is not None and model.k!=k: raise ValueError("model and engine quantile counts differ")
        if shortlist_only and model is None: raise ValueError("shortlist_only requires model")
        self.model=model; self.top_k=top_k; self.shortlist_only=shortlist_only
        if not self.refs or len({f.name for f in self.refs})!=len(self.refs): raise ValueError('unique nonempty references required')
        self.banks={}
        for i,f in enumerate(self.refs):
            t=f.sample(bank_size,seed+i)
            self.banks[f.name]=(t,np.stack([shape(f.distribution(x),self.u) for x in t]))
    def nearest(self,dist,metric='shape',refine=True,starts=2):
        if metric not in ('shape','full'): raise ValueError('metric must be shape or full')
        if starts<1: raise ValueError('starts must be positive')
        q=shape(dist,self.u); rows=[]
        # Shape-trained embeddings cannot safely screen full-distribution distances.
        refs=self.refs
        if self.model is not None and metric=="shape":
            from .neural import retrieve
            names=[r["family"] for r in retrieve(self.model,self,q,k=self.top_k)]
            priority={name:i for i,name in enumerate(names)}
            refs=sorted(refs,key=lambda f:priority.get(f.name,len(names)))
            if self.shortlist_only: refs=[f for f in refs if f.name in priority]
        for f in refs:
            ts,qs=self.banks[f.name]
            def loss(t):
                g=f.distribution(t)
                return robust_distance(q,shape(g,self.u)) if metric=='shape' else cdf_grid_distance(dist,g,self.k)
            ds=np.sqrt(np.mean((qs-q)**2,axis=1)) if metric=='shape' else np.array([loss(t) for t in ts])
            idx=np.argsort(ds); best=float(ds[idx[0]]); pars=ts[idx[0]]; converged=None
            if refine and len(f.names):
                seeds=[ts[i] for i in idx[:starts]]
                if metric=='full':
                    lo,hi=np.asarray(f.bounds).T; mid=(lo+hi)/2
                    seeds.append(mid)
                    for j in range(len(mid)):
                        for boundary in (lo[j],hi[j]):
                            t=mid.copy(); t[j]=boundary; seeds.append(t)
                for initial in seeds:
                    if metric=='full':
                        # Smooth CDF residual warm start before the nonsmooth sup-grid objective.
                        x=dist.ppf(self.u); target=dist.cdf(x); lo,hi=np.asarray(f.bounds).T
                        ls=least_squares(lambda t:f.distribution(t).cdf(x)-target,initial,bounds=(lo,hi),max_nfev=100,gtol=1e-12,ftol=1e-12,xtol=1e-12)
                        initial=ls.x; lv=loss(initial)
                        if lv<=best: best=float(lv); pars=initial; converged=bool(ls.success)
                    result=minimize(loss,initial,bounds=f.bounds,method='Powell',options={'maxiter':45,'xtol':1e-5,'ftol':1e-9})
                    if np.isfinite(result.fun) and result.fun<=best:
                        best=float(result.fun); pars=result.x; converged=bool(result.success)
            rows.append({'family':f.name,'distance':best,'parameters':dict(zip(f.names,map(float,pars))),'optimizer_converged':converged})
        return sorted(rows,key=lambda a:a['distance'])
    def assess(self,candidate,n=24,delta=.05,metric='shape',refine=True,theta_samples=None):
        if not 0<=delta<=1: raise ValueError('delta outside [0,1]')
        if candidate.name in {f.name for f in self.refs}: raise ValueError('remove candidate itself from reference catalogue')
        ts=candidate.sample(n,self.seed) if theta_samples is None else np.asarray(theta_samples,float)
        if ts.ndim!=2 or len(ts)==0: raise ValueError('nonempty 2D theta_samples required')
        points=[]
        for t in ts:
            dist=candidate.distribution(t)
            screen=validate(dist,self.k,full_integral=False)
            if not screen['passed_numerical_screen']:
                raise ValueError(f'candidate failed numerical validity screen at {t.tolist()}: {screen}')
            ranking=self.nearest(dist,metric,refine)
            points.append({'validation':screen,'theta':dict(zip(candidate.names,map(float,t))),'lni_estimate':ranking[0]['distance'],'nearest':ranking[0]['family'],'ranking':ranking})
        v=np.array([p['lni_estimate'] for p in points]); thresholds=np.linspace(0,1,101)
        return {'candidate':candidate.name,'metric':metric,'candidate_bounds':dict(zip(candidate.names,candidate.bounds)), 'reference_bounds':{f.name:dict(zip(f.names,f.bounds)) for f in self.refs},'seed':self.seed,'quantiles':self.k,'design':'user supplied' if theta_samples is not None else 'equal-weight finite grid / Latin hypercube on raw parameter box','delta':delta,'n_evaluated':len(ts),'FNI_estimate':float(v.max()),'ANI_estimate':float(v.mean()),'NCI_estimate':float(np.mean(v>delta)),'RI_estimate':float(np.mean(v<=delta)),'median':float(np.median(v)),'q90':float(np.quantile(v,.9)),'coverage_curve':[{'delta':float(t),'coverage':float(np.mean(v>t))} for t in thresholds],'points':points,'search_mode':('neural_shortlist_approximation' if self.model is not None and self.shortlist_only and metric=='shape' else 'neural_prioritized_full_bank' if self.model is not None and metric=='shape' else 'full_bank'),'status':'numerical approximation; no novelty certificate','warnings':(['Neural shortlist may miss closer reference families and overestimate novelty; rerun with shortlist_only=False.'] if self.shortlist_only and metric=='shape' else [])+['Finite parameter boxes, quantile/CDF grids and local optimization; neither global distance nor FNI is certified.','Equal weights describe the sampled design, not an invariant measure of shape space.','Full metric uses a grid approximation to Kolmogorov distance. Shape comparison ignores location and scale.']}
