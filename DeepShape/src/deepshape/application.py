"""Reproducible small real-data illustration; no iid claim about sorted failures."""
import numpy as np
from scipy import stats
from .geometry import shape,grid,robust_distance
# R boot::aircondit (Proschan 1963); sorted intervals, ninth aircraft.
AIRCONDIT=np.array([3,5,7,18,43,85,91,98,100,130,230,487],dtype=float)
SOURCE='https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/boot/aircondit.csv'
# Seventh aircraft: R boot::aircondit7, source CSV independently retrieved.
AIRCONDIT7=np.array([3,5,5,13,14,15,22,22,23,30,36,39,44,46,50,72,79,88,97,102,139,188,197,210],dtype=float)
SOURCE7='https://github.com/vincentarelbundock/Rdatasets/blob/master/csv/boot/aircondit7.csv'
def fit_lifetime(x=AIRCONDIT):
    x=np.asarray(x,float)
    if x.ndim!=1 or len(x)<4 or not np.isfinite(x).all() or np.any(x<=0): raise ValueError('need >=4 positive finite observations')
    rows=[]; base=stats.expon(scale=x.mean()); u=grid(999)
    for name,dist in [('exponential',stats.expon),('weibull',stats.weibull_min),('gamma',stats.gamma),('lognormal',stats.lognorm)]:
        params=dist.fit(x,floc=0); fitted=dist(*params); ll=float(fitted.logpdf(x).sum()); p=len(params)-1; n=len(x); aic=2*p-2*ll
        rows.append({'family':name,'parameters':list(map(float,params)),'loglik':ll,'AIC':aic,'AICc':aic+2*p*(p+1)/(n-p-1) if n>p+1 else None,'BIC':p*np.log(n)-2*ll,'shape_distance_to_fitted_exponential':robust_distance(shape(fitted,u),shape(base,u))})
    return {'n':len(x),'mean':float(x.mean()),'fits':sorted(rows,key=lambda a:a['AIC']),'scope':'descriptive fit only; no out-of-sample utility or iid test; shape distance to fitted exponential is not family novelty'}

def exponential_censored_fit(times,event):
    """Exponential MLE for independent right-censored observations (no left truncation).

    This is a descriptive likelihood fit, not a censored novelty test.
    """
    t=np.asarray(times,float); e=np.asarray(event)
    if t.ndim!=1 or e.shape!=t.shape or not len(t) or not np.isfinite(t).all() or np.any(t<0) or not np.isin(e,[0,1]).all() or t.sum()<=0: raise ValueError('invalid right-censored data')
    d=int(e.sum()); exposure=float(t.sum())
    if d==0: return {'rate_mle':None,'events':0,'exposure':exposure,'status':'no positive finite interior MLE'}
    rate=d/exposure; ll=d*np.log(rate)-rate*exposure
    return {'rate_mle':float(rate),'events':d,'exposure':exposure,'loglik':float(ll),'AIC':float(2-2*ll),'scope':'independent right censoring; descriptive exponential likelihood only; no censored novelty test'}
