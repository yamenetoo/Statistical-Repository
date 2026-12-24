"""Monte Carlo and predictive evaluation; fixed-bank inference is not full-family inference."""
import math
import numpy as np
from scipy import stats
from .inference import dkw_test
from .application import AIRCONDIT

def empirical_ks(x,dist):
    x=np.asarray(x,float)
    if x.ndim!=1 or not x.size or not np.isfinite(x).all(): raise ValueError("need finite one-dimensional data")
    x=np.sort(x); n=len(x); y=np.asarray(dist.cdf(x),float); i=np.arange(1,n+1)
    if y.shape!=x.shape or not np.isfinite(y).all() or np.any((y<0)|(y>1)) or np.any(np.diff(y)<-1e-12): raise ValueError("invalid reference CDF")
    return float(max(np.max(i/n-y),np.max(y-(i-1)/n)))

def fixed_bank_test(x,refs,delta=.05,alpha=.05):
    if not refs or not len(x): raise ValueError('nonempty sample and reference bank required')
    t=min(empirical_ks(x,g) for g in refs)
    return {'statistic':t,**dkw_test(len(x),delta,alpha,certified_lower=t),'scope':'exact empirical KS distance to finite fixed bank of continuous CDFs; not all parameters in a family'}

def monte_carlo(scenarios=None,sizes=(30,100,500,2000),repetitions=500,delta=.05,alpha=.05,seed=42):
    if repetitions<1 or any(n<1 for n in sizes): raise ValueError('positive repetitions and sizes required')
    refs=[stats.expon(),stats.gamma(2),stats.weibull_min(2)]
    scenarios=scenarios or [('null_exponential',refs[0]),('null_gamma',refs[1]),('alternative_normal',stats.norm()),('alternative_lognormal',stats.lognorm(1.7))]
    rng=np.random.default_rng(seed); rows=[]
    for name,p in scenarios:
        for n in sizes:
            successes=sum(fixed_bank_test(p.rvs(size=n,random_state=rng),refs,delta,alpha)['reject'] for _ in range(repetitions)); rate=successes/repetitions
            ci=stats.binomtest(successes,repetitions).proportion_ci(confidence_level=.95,method='wilson')
            rows.append({'scenario':name,'n':n,'rejections':successes,'repetitions':repetitions,'rate':rate,'ci95':[float(ci.low),float(ci.high)]})
    return {'rows':rows,'seed':seed,'alpha':alpha,'delta':delta,'scope':'iid simulations; finite fixed bank, not continuous composite families; alternative labels describe generating scenarios, not a proof of separation'}

def predictive_cv(x=AIRCONDIT,folds=4,seed=42,ordered=False):
    """Same splits for all models, no model selection on test folds. Descriptive paired CV.
    Ordered=True uses forward validation, not random splits. No independence confidence claim.
    """
    x=np.asarray(x,float)
    if not np.isfinite(x).all() or np.any(x<=0) or not 2<=folds<=len(x)//2: raise ValueError('positive data and valid folds required')
    indices=np.arange(len(x)); rng=np.random.default_rng(seed)
    if not ordered: rng.shuffle(indices)
    chunks=np.array_split(indices,folds); rows=[]
    models=[('exponential',stats.expon),('weibull',stats.weibull_min),('gamma',stats.gamma),('lognormal',stats.lognorm)]
    for name,d in models:
        scores=[]
        for j,test in enumerate(chunks):
            train=np.concatenate(chunks[:j] if ordered else [c for i,c in enumerate(chunks) if i!=j]) if (not ordered or j) else np.array([],int)
            if len(train)<3: continue
            fit=d(*d.fit(x[train],floc=0)); loss=-fit.logpdf(x[test]); scores.extend(map(float,loss))
        rows.append({'family':name,'mean_test_nll':float(np.mean(scores)),'test_observations':len(scores)})
    baseline=next(r['mean_test_nll'] for r in rows if r['family']=='exponential')
    for r in rows: r['utility_vs_predefined_exponential']=baseline-r['mean_test_nll']
    return {'models':sorted(rows,key=lambda a:a['mean_test_nll']),'folds':folds,'seed':seed,'ordered':ordered,'scope':'descriptive CV; sorted boot::aircondit data do not establish independent chronological observations; no statistical significance claimed'}

def composite_exponential_test(x,rate_bounds=(.25,4.),delta=.05,alpha=.05,*,evaluation_error=None,tol=.001,max_nodes=5000):
    """DKW against a continuous bounded rate family, conditional on numerical error.

    Without an independently justified evaluation-error bound, do not issue a rejection.
    The derivative of the exponential CDF in the rate is bounded by 1/(e*min(rate)).
    """
    from .certify import global_min_bounds
    x=np.asarray(x,float)
    if x.ndim!=1 or not x.size or not np.isfinite(x).all(): raise ValueError('need finite one-dimensional data')
    lo,hi=rate_bounds
    if not 0<lo<hi or not np.isfinite([lo,hi]).all(): raise ValueError('invalid rate bounds')
    r=global_min_bounds(lambda t:empirical_ks(x,stats.expon(scale=1/t[0])),[(lo,hi)],1/(math.e*lo),tol,max_nodes,0. if evaluation_error is None else evaluation_error)
    lower=max(0.,r['lower']); upper=min(1.,r['upper'])
    return {'interval':[lower,upper],'rate_bounds':[lo,hi],'optimization':r,**dkw_test(len(x),delta,alpha,certified_lower=None if evaluation_error is None else lower),'scope':'continuous exponential rate box only; rejection conditional on independently justified numerical error bound and iid complete data'}

def bootstrap_design(lni,delta=.05,*,iid_design=False,repetitions=2000,seed=42):
    """Percentile intervals for ANI/NCI when LNI values are iid draws from a fixed design measure.

    Does not include numerical, catalogue, optimization or supremum uncertainty.
    """
    v=np.asarray(lni,float)
    if not iid_design: raise ValueError('iid design required; not valid for a Latin hypercube or deterministic grid')
    if v.ndim!=1 or len(v)<2 or not np.isfinite(v).all() or np.any((v<0)|(v>1)) or not 0<=delta<=1 or repetitions<1: raise ValueError('invalid inputs')
    rng=np.random.default_rng(seed); means=[]; coverage=[]
    for _ in range(repetitions):
        a=rng.choice(v,size=len(v),replace=True); means.append(a.mean()); coverage.append(np.mean(a>delta))
    return {'ANI':float(v.mean()),'NCI':float(np.mean(v>delta)),'ANI_ci95':np.quantile(means,[.025,.975]).tolist(),'NCI_ci95':np.quantile(coverage,[.025,.975]).tolist(),'seed':seed,'repetitions':repetitions,'scope':'percentile bootstrap for iid design points only; approximate intervals, not a certificate or FNI interval'}
