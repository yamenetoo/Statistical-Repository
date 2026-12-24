"""Reproducible small real-data illustration; no iid claim about sorted failures."""
import numpy as np
from scipy import stats
from .geometry import shape,grid,robust_distance
# R boot::aircondit (Proschan 1963); sorted intervals, ninth aircraft.
AIRCONDIT=np.array([3,5,7,18,43,85,91,98,100,130,230,487],dtype=float)
SOURCE='https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/boot/aircondit.csv'
def fit_lifetime(x=AIRCONDIT):
    x=np.asarray(x,float)
    if x.ndim!=1 or len(x)<4 or not np.isfinite(x).all() or np.any(x<=0): raise ValueError('need >=4 positive finite observations')
    rows=[]; base=stats.expon(scale=x.mean()); u=grid(999)
    for name,dist in [('exponential',stats.expon),('weibull',stats.weibull_min),('gamma',stats.gamma),('lognormal',stats.lognorm)]:
        params=dist.fit(x,floc=0); fitted=dist(*params); ll=float(fitted.logpdf(x).sum()); p=len(params)-1; n=len(x); aic=2*p-2*ll
        rows.append({'family':name,'parameters':list(map(float,params)),'loglik':ll,'AIC':aic,'AICc':aic+2*p*(p+1)/(n-p-1) if n>p+1 else None,'BIC':p*np.log(n)-2*ll,'shape_distance_to_fitted_exponential':robust_distance(shape(fitted,u),shape(base,u))})
    return {'n':len(x),'mean':float(x.mean()),'fits':sorted(rows,key=lambda a:a['AIC']),'scope':'descriptive fit only; no out-of-sample utility or iid test; shape distance to fitted exponential is not family novelty'}
