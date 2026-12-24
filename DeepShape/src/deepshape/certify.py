"""Global bounds for certified Lipschitz objectives on compact boxes.
No Lipschitz constant is inferred from sample gradients. User-supplied constants must be proved.
"""
import heapq,itertools,math
import numpy as np

def ks_bounds(a,b,k=199):
    """Bounds using monotonic CDF envelopes between quantile knots, including tails.
    Valid for exact evaluations of continuous CDFs; evaluation_error can be handled by caller.
    """
    u=(np.arange(k)+.5)/k; x=np.unique(np.r_[a.ppf(u),b.ppf(u)])
    A=np.r_[0,a.cdf(x),1]; B=np.r_[0,b.cdf(x),1]
    return float(np.max(np.abs(A-B))),float(min(1,max(np.max(A[1:]-B[:-1]),np.max(B[1:]-A[:-1]))))

def global_min_bounds(objective,bounds,lipschitz,tol=.001,max_nodes=10000,evaluation_error=0.):
    """Certified conditional on valid L for Euclidean norm and uniform eval error."""
    box=np.asarray(bounds,float).reshape(-1,2)
    if lipschitz<0 or evaluation_error<0 or tol<=0 or max_nodes<1 or not np.isfinite(box).all() or np.any(box[:,0]>=box[:,1]): raise ValueError('invalid certificate inputs')
    if not np.isfinite([lipschitz,evaluation_error,tol]).all(): raise ValueError('nonfinite certificate inputs')
    counter=itertools.count(); heap=[]; best=math.inf; arg=None; count=0
    def add(b):
        nonlocal best,arg,count
        mid=b.mean(axis=1); val=float(objective(mid)); count+=1
        if not math.isfinite(val): raise ValueError('nonfinite objective')
        rad=np.linalg.norm((b[:,1]-b[:,0])/2); lo=val-evaluation_error-lipschitz*rad; hi=val+evaluation_error
        if hi<best: best=hi; arg=mid.tolist()
        heapq.heappush(heap,(float(lo),next(counter),b))
    add(box)
    while heap and best-heap[0][0]>tol and count+2<=max_nodes and len(box):
        lo,_,b=heapq.heappop(heap)
        if lo>=best: continue
        j=int(np.argmax(b[:,1]-b[:,0])); m=b[j].mean(); left=b.copy(); right=b.copy(); left[j,1]=m; right[j,0]=m; add(left); add(right)
    lower=min(best,heap[0][0]) if heap else best
    return {'lower':lower,'upper':best,'gap':best-lower,'argmin_candidate':arg,'evaluations':count,'tolerance_met':best-lower<=tol,'scope':'conditional on proven Lipschitz constant and uniform evaluation-error bound; finite box only'}

def novelty_bounds(intervals,coverage_error=None):
    """Conditional bounds from valid LNI intervals; no implicit covering guarantee."""
    a=np.asarray(intervals,float)
    if a.ndim!=2 or a.shape[1]!=2 or not len(a) or not np.isfinite(a).all() or np.any(a[:,0]>a[:,1]) or np.any((a<0)|(a>1)):
        raise ValueError('invalid LNI intervals')
    if coverage_error is not None and (not np.isfinite(coverage_error) or not 0<=coverage_error<=1):
        raise ValueError('invalid coverage error')
    return {'FNI_lower':float(a[:,0].max()),'FNI_upper':1. if coverage_error is None else float(min(1,a[:,1].max()+coverage_error)),
            'coverage_error':coverage_error,'nontrivial_upper_conditional':coverage_error is not None,
            'design_ANI_lower':float(a[:,0].mean()),'design_ANI_upper':float(a[:,1].mean()),
            'scope':'conditional on valid LNI intervals; without a proved covering error only the trivial upper bound 1 is reported; ANI is a finite-design mean'}

def certified_exponential_distance(candidate,rate_bounds=(.25,4.),k=999,tol=.005,max_nodes=5000,*,evaluation_error=0.):
    """Illustrative conditional KS infimum certificate against a compact exponential-rate family.
    Exact arithmetic quantile bracket width <= 1/k; evaluation_error is an extra proven
    uniform numerical error in CDF values/quantile-grid bracket, not an estimated float error.
    """
    from scipy import stats
    a,b=rate_bounds
    if not 0<a<b or k<9: raise ValueError('positive rate interval and k>=9 required')
    def loss(t):
        lo,hi=ks_bounds(candidate,stats.expon(scale=1/t[0]),k)
        return (lo+hi)/2
    r=global_min_bounds(loss,[(a,b)],1/(math.e*a),tol,max_nodes,1/(2*k)+evaluation_error)
    r['lower']=max(0,r['lower']); r['upper']=min(1,r['upper']); r['gap']=r['upper']-r['lower']; r['scope']='exponential rate family on finite box; exact CDF/quantile arithmetic or independently justified floating-point error required'
    return r
