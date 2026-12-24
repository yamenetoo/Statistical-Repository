"""Finite search domains, not entire mathematical families."""
from dataclasses import dataclass
from typing import Callable
import numpy as np
from scipy import stats
from scipy.stats import qmc

@dataclass(frozen=True)
class Family:
    name: str
    names: tuple[str, ...]
    bounds: tuple[tuple[float,float], ...]
    factory: Callable
    group: str = 'classical'
    source: str = 'https://docs.scipy.org/doc/scipy/reference/stats.html'
    def __post_init__(self):
        if len(self.names) != len(self.bounds) or len(set(self.names)) != len(self.names):
            raise ValueError('parameter names/bounds mismatch')
        if any(not np.isfinite([a,b]).all() or a>=b for a,b in self.bounds):
            raise ValueError('finite increasing bounds required')
    def distribution(self, theta=()):
        t=np.asarray(theta,dtype=float)
        if t.shape != (len(self.names),) or not np.isfinite(t).all():
            raise ValueError('invalid parameter vector')
        if any(not a<=x<=b for x,(a,b) in zip(t,self.bounds)):
            raise ValueError('parameter outside configured search box')
        return self.factory(*t)
    def sample(self,n=64,seed=42):
        if n<1: raise ValueError('n must be positive')
        p=len(self.names)
        if not p: return np.empty((1,0))
        lo,hi=np.asarray(self.bounds).T
        if p==1: return np.linspace(lo[0],hi[0],n)[:,None] if n>1 else ((lo+hi)/2)[None,:]
        x=qmc.scale(qmc.LatinHypercube(p,seed=seed).random(n),lo,hi)
        return x

class CEGP:
    """CEGP generated from an exponential baseline with rate > 0."""
    def __init__(self,lam,alpha,rate=1.):
        if min(lam,alpha,rate)<=0: raise ValueError('positive parameters required')
        self.lam,self.alpha,self.rate=lam,alpha,rate
        self.base=stats.expon(scale=1/rate)
    def cdf(self,x): return np.expm1(self.lam*self.base.cdf(x)**self.alpha)/np.expm1(self.lam)
    def ppf(self,u): return self.base.ppf((np.log1p(np.asarray(u)*np.expm1(self.lam))/self.lam)**(1/self.alpha))
    def pdf(self,x):
        x=np.asarray(x); g=self.base.cdf(x)
        with np.errstate(divide='ignore',invalid='ignore'):
            out=self.lam*self.alpha*self.base.pdf(x)*g**(self.alpha-1)*np.exp(self.lam*g**self.alpha)/np.expm1(self.lam)
        return np.where(x<0,0,out)
    def rvs(self,size,random_state=None): return self.ppf(np.random.default_rng(random_state).random(size))

class Kumaraswamy:
    def __init__(self,a,b): self.a,self.b=a,b
    def cdf(self,x):
        x=np.clip(np.asarray(x),0,1)
        with np.errstate(divide='ignore'): return -np.expm1(self.b*np.log1p(-x**self.a))
    def ppf(self,u): return (-np.expm1(np.log1p(-np.asarray(u))/self.b))**(1/self.a)
    def pdf(self,x):
        x=np.asarray(x); z=np.clip(x,0,1)
        with np.errstate(divide='ignore',invalid='ignore'): y=self.a*self.b*z**(self.a-1)*(1-z**self.a)**(self.b-1)
        return np.where((x<0)|(x>1),0,y)
    def rvs(self,size,random_state=None): return self.ppf(np.random.default_rng(random_state).random(size))

def catalogue():
    b=(.35,6.); c=(.5,5.); pos=(.3,4.)
    def f(name,dist,names=(),bounds=(),group='classical'):
        return Family(name,names,bounds,dist,group)
    # Fixed location and scale unless explicitly supplied; shape-oriented reference boxes.
    fs=[f('normal',stats.norm),f('exponential',stats.expon,group='lifetime'),f('uniform',stats.uniform),f('logistic',stats.logistic),f('laplace',stats.laplace),f('cauchy',stats.cauchy,group='heavy_tail'),f('gumbel',stats.gumbel_r),f('reverse_gumbel',stats.gumbel_l),f('halfnormal',stats.halfnorm),f('rayleigh',stats.rayleigh),f('half_cauchy',stats.halfcauchy,group='heavy_tail'),f('gamma',stats.gamma,('a',),(b,),'lifetime'),f('weibull',stats.weibull_min,('c',),(b,),'lifetime'),f('lognormal',stats.lognorm,('s',),((.15,2.),),'lifetime'),f('student_t',stats.t,('df',),((.5,40.),),'heavy_tail'),f('pareto',stats.pareto,('b',),(b,),'heavy_tail'),f('beta',stats.beta,('a','b'),(b,b),'bounded'),f('kumaraswamy',Kumaraswamy,('a','b'),(b,b),'bounded'),f('generalized_gamma',stats.gengamma,('a','c'),(b,c),'lifetime'),f('burr12',stats.burr12,('c','d'),(c,c),'heavy_tail'),f('fisk',stats.fisk,('c',),(c,),'heavy_tail'),f('gompertz',stats.gompertz,('c',),(pos,),'lifetime'),f('invgauss',stats.invgauss,('mu',),(pos,)),f('invgamma',stats.invgamma,('a',),(c,),'heavy_tail'),f('chi',stats.chi,('df',),(c,)),f('chi2',stats.chi2,('df',),(c,)),f('nakagami',stats.nakagami,('nu',),(c,)),f('powerlaw',stats.powerlaw,('a',),(b,),'bounded'),f('genlogistic',stats.genlogistic,('c',),(c,)),f('skewnormal',stats.skewnorm,('a',),((-8.,8.),))]
    src='https://doi.org/10.1186/s40488-016-0052-1'
    fs += [Family('cegp_exp',('lam','alpha'),(pos,(.5,5.)),CEGP,'generated',src),Family('zubair_exp',('lam',),(pos,),lambda l:CEGP(l,2.),'generated','https://doi.org/10.1007/s40745-018-0169-9'),Family('redundant_exp',('alpha','beta'),((.5,2.),(.5,2.)),lambda a,b:stats.expon(scale=1/(a*b)),'synthetic','constructed example'),Family('exp_rate',('rate',),((.25,4.),),lambda r:stats.expon(scale=1/r),'lifetime')]
    return {f.name:f for f in fs}
