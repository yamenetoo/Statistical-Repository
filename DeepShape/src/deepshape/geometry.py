"""Finite numerical screens for continuous laws; never mathematical proofs."""
import warnings
import numpy as np
from scipy.integrate import quad, IntegrationWarning
from numpy.polynomial.legendre import leggauss

_NODES, _WEIGHTS = leggauss(16)

def grid(k=199):
    if k<9: raise ValueError('at least 9 quantiles required')
    return (np.arange(k)+.5)/k

def shape(dist,u):
    q=np.asarray(dist.ppf(u),float)
    q25,m,q75=dist.ppf(np.array([.25,.5,.75])); iqr=q75-q25
    if not np.isfinite(q).all() or not np.isfinite(iqr) or iqr<=0 or np.any(np.diff(q)<-1e-10):
        raise ValueError('invalid quantile representation')
    return np.arctan((q-m)/iqr)/np.pi

def robust_distance(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or not a.size or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('incompatible or nonfinite shapes')
    return float(np.sqrt(np.mean((a-b)**2)))

def cdf_grid_distance(a,b,k=199):
    u=grid(k); x=np.unique(np.r_[a.ppf(u),b.ppf(u)])
    if not np.isfinite(x).all(): raise ValueError('nonfinite quantiles')
    A,B=np.asarray(a.cdf(x),float),np.asarray(b.cdf(x),float)
    if A.shape!=x.shape or B.shape!=x.shape or not np.isfinite(A).all() or not np.isfinite(B).all() or np.any((A<0)|(A>1)|(B<0)|(B>1)):
        raise ValueError('invalid CDF values')
    return float(np.max(np.abs(A-B)))

def validate(dist,k=199,*,full_integral=True):
    """Check CDF/PPF, PDF mass, local derivative and available support.

    Fast mode integrates probability-grid cells over the central interval;
    full mode additionally integrates both tails. Neither certifies a law.
    """
    u=grid(k); result={'passed_numerical_screen':False,'proof':False,'full_integral_requested':bool(full_integral),'checks':{},'errors':[],'scope':'finite numerical checks; central mass only in fast mode; integration estimates are not certificates'}
    checks=result['checks']
    try:
        q=np.asarray(dist.ppf(u),float); c=np.asarray(dist.cdf(q),float); p=np.asarray(dist.pdf(q),float)
        if any(v.shape!=u.shape or not np.isfinite(v).all() for v in (q,c,p)):
            raise ValueError('nonfinite or incompatible PDF/CDF/PPF arrays')
        result['cdf_ppf_max_error']=float(np.max(np.abs(c-u)))
        checks['cdf_ppf']=result['cdf_ppf_max_error']<1e-5
        checks['monotonicity']=bool(np.all(np.diff(q)>0) and np.all(np.diff(c)>=-1e-12))
        checks['cdf_range']=bool(np.all((c>=0)&(c<=1)))
        checks['pdf_nonnegative']=bool(np.all(p>=0))
        if not all(checks.values()): return result
        # Integrate each quantile cell, not a single enormous tail interval.
        widths=np.diff(q); mid=q[:-1]+widths/2
        nodes=mid[:,None]+widths[:,None]/2*_NODES
        dens=np.asarray(dist.pdf(nodes.ravel()),float).reshape(nodes.shape)
        if not np.isfinite(dens).all() or np.any(dens<0): raise ValueError('invalid density inside integration cells')
        masses=widths/2*(dens@_WEIGHTS); target=np.diff(c)
        central=float(np.sum(masses)); result['central_pdf_mass']=central
        result['central_cdf_mass']=float(c[-1]-c[0])
        result['max_cell_mass_error']=float(np.max(np.abs(masses-target)))
        checks['central_mass']=bool(abs(central-(c[-1]-c[0]))<=2e-3 and np.all(np.abs(masses-target)<=np.maximum(2e-5,.03*target)))
        # Differentiate CDF at interior points using local quantile spacing.
        h=np.minimum(widths[:-1],widths[1:])*1e-3
        xp=q[1:-1]+h; xm=q[1:-1]-h
        deriv=(np.asarray(dist.cdf(xp))-np.asarray(dist.cdf(xm)))/(xp-xm)
        scale=np.maximum(np.maximum(np.abs(deriv),np.abs(p[1:-1])),1e-300)
        checks['pdf_cdf_derivative']=bool(np.isfinite(deriv).all() and np.all(np.abs(deriv-p[1:-1])<=.02*scale+1e-10))
        lo,hi=dist.support() if callable(getattr(dist,'support',None)) else (-np.inf,np.inf)
        checks['support']=bool(lo<hi and q[0]>=lo and q[-1]<=hi)
        if np.isfinite(lo): checks['support']=checks['support'] and bool(abs(float(dist.cdf(lo)))<1e-7)
        if np.isfinite(hi): checks['support']=checks['support'] and bool(abs(float(dist.cdf(hi))-1)<1e-7)
        if full_integral and all(checks.values()):
            with warnings.catch_warnings():
                warnings.simplefilter('error',IntegrationWarning)
                def f(x):
                    y=float(np.asarray(dist.pdf(x)))
                    if not np.isfinite(y) or y<0: raise ValueError('invalid density during tail integration')
                    return y
                left,le=quad(f,lo,float(q[0]),epsabs=1e-7,limit=150)
                right,re=quad(f,float(q[-1]),hi,epsabs=1e-7,limit=150)
            result['pdf_integral_estimate']=central+left+right
            result['tail_quadrature_error_estimate']=le+re
            checks['full_mass']=bool(abs(left-c[0])<=2e-4 and abs(right-(1-c[-1]))<=2e-4 and abs(central+left+right-1)<=2e-3 and le+re<=1e-4)
        result['passed_numerical_screen']=bool(all(checks.values()) and (not full_integral or checks.get('full_mass',False)))
    except Exception as exc:
        result['errors'].append(str(exc)); result['passed_numerical_screen']=False
    result['scope']='finite numerical checks; central mass only in fast mode; integration estimates are not certificates'
    return result
