import numpy as np

def local_rank(family,theta,x=None,rtol=1e-6):
    theta=np.asarray(theta,float); p=len(theta)
    if p==0: return {'rank':0,'PRI_local':None,'singular_values':[]}
    dist=family.distribution(theta)
    if x is None: x=dist.ppf(np.linspace(.05,.95,81))
    J=[]
    for i,(lo,hi) in enumerate(family.bounds):
        h=1e-5*max(1.,abs(theta[i])); a=theta.copy(); b=theta.copy()
        a[i]=max(lo,theta[i]-h); b[i]=min(hi,theta[i]+h)
        J.append((family.distribution(b).cdf(x)-family.distribution(a).cdf(x))/(b[i]-a[i]))
    # Scale columns by search-box width to reduce dependence on physical units.
    A=np.array(J).T*np.array([b-a for a,b in family.bounds]); s=np.linalg.svd(A,compute_uv=False)
    r=int(np.sum(s>rtol*s[0])) if s[0]>0 else 0
    return {'rank':r,'PRI_local':1-r/p,'singular_values':s.tolist(),'rtol':rtol,'scope':'finite-difference local rank diagnostic; not global identifiability proof'}

def rank_profile(family,n=16,seed=42,rtol=1e-6):
    """Sample local ranks across the configured box; not global injectivity evidence."""
    rows=[{'theta':list(map(float,t)),**local_rank(family,t,rtol=rtol)} for t in family.sample(n,seed)]
    return {'points':rows,'max_observed_rank':max(r['rank'] for r in rows),'scope':'sampled numerical local rank diagnostics; global identifiability remains unresolved'}
