import numpy as np

def grid(k=199):
    if k<9: raise ValueError('at least 9 quantiles required')
    return (np.arange(k)+.5)/k

def shape(dist,u):
    q=np.asarray(dist.ppf(u),float)
    q25,m,q75=dist.ppf(np.array([.25,.5,.75])); iqr=q75-q25
    if not np.isfinite(q).all() or not np.isfinite(iqr) or iqr<=0 or np.any(np.diff(q)<-1e-10):
        raise ValueError('invalid quantile representation')
    return np.arctan((q-m)/iqr)/np.pi

def robust_distance(a,b): return float(np.sqrt(np.mean((np.asarray(a)-np.asarray(b))**2)))

def cdf_grid_distance(a,b,k=199):
    u=grid(k); x=np.unique(np.r_[a.ppf(u),b.ppf(u)])
    return float(np.max(np.abs(a.cdf(x)-b.cdf(x))))

def validate(dist,k=199):
    u=grid(k); q=np.asarray(dist.ppf(u)); c=np.asarray(dist.cdf(q))
    p=np.asarray(dist.pdf(q)); err=float(np.max(np.abs(c-u)))
    ok=bool(np.isfinite(q).all() and np.isfinite(c).all() and np.isfinite(p).all() and np.min(p)>=0 and np.all(np.diff(q)>=0) and err<1e-5)
    return {'passed_numerical_screen':ok,'cdf_ppf_max_error':err,'proof':False}
