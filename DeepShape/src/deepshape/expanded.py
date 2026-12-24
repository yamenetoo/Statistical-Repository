"""Reproducible, source-linked reference catalogue; constructions are not claims of novelty."""
import numpy as np
from scipy import stats, special
from .catalogue import Family,catalogue
from .geometry import validate

class Generated:
    def __init__(self, base, kind, a, b=1):
        self.base,self.kind,self.a,self.b=base,kind,a,b
    def cdf(self,x):
        u=np.clip(self.base.cdf(x),0,1); a,b=self.a,self.b
        if self.kind=='beta': return special.betainc(a,b,u)
        if self.kind=='kumaraswamy': return -np.expm1(b*np.log1p(-u**a))
        return u**a
    def ppf(self,u):
        a,b=self.a,self.b; u=np.asarray(u)
        if self.kind=='beta': v=special.betaincinv(a,b,u)
        elif self.kind=='kumaraswamy': v=(-np.expm1(np.log1p(-u)/b))**(1/a)
        else: v=u**(1/a)
        return self.base.ppf(v)
    def pdf(self,x):
        u=np.clip(self.base.cdf(x),0,1); a,b=self.a,self.b
        with np.errstate(divide='ignore',invalid='ignore'):
            if self.kind=='beta': v=stats.beta.pdf(u,a,b)
            elif self.kind=='kumaraswamy': v=a*b*u**(a-1)*(1-u**a)**(b-1)
            else: v=a*u**(a-1)
            return np.where(self.base.pdf(x)==0,0,self.base.pdf(x)*v)
    def rvs(self,size,random_state=None): return self.ppf(np.random.default_rng(random_state).random(size))

def expanded_catalogue(screen=True, *, audit=None):
    """Base catalogue + SciPy native continuous families + generator/baseline instances.
    Domains are finite experiment boxes. SciPy parameters without reliable default bounds
    are excluded, never silently interpreted as arbitrary positive shapes.
    """
    cat=catalogue()
    def excluded(name,reason):
        if audit is not None: audit.append({"id":name,"reason":reason})
    def passed(f,n,seed):
        if not screen: return True
        for t in f.sample(n,seed):
            r=validate(f.distribution(t),49,full_integral=False)
            if not r["passed_numerical_screen"]:
                excluded(f.name,str(r)); return False
        return True
    native=['alpha','anglit','arcsine','argus','bradford','burr','cosine','crystalball','dgamma','dweibull','erlang','exponnorm','exponweib','exponpow','fatiguelife','foldcauchy','foldnorm','genextreme','genhalflogistic','gennorm','genpareto','gilbrat','gibrat','gumbel_r','halfgennorm','halflogistic','hypsecant','invgamma','invweibull','johnsonsb','johnsonsu','kappa3','ksone','kstwobign','levy','levy_l','loggamma','loglaplace','loguniform','lomax','maxwell','mielke','moyal','nct','norminvgauss','pareto','pearson3','powerlognorm','powernorm','rdist','recipinvgauss','rice','semicircular','trapezoid','triang','truncexpon','tukeylambda','vonmises_line','wald','weibull_max','wrapcauchy']
    # Explicit domains for signed, bounded, or coupled shape parameters.
    special_bounds={'genextreme':((-.3,.3),),'genpareto':((-.2,.7),),'pearson3':((-.8,.8),),'triang':((.1,.9),),'trapezoid':((.05,.35),(.65,.95)),'crystalball':((1.,3.),(1.5,5.)),'johnsonsb':((-2.,2.),(.7,3.)),'johnsonsu':((-2.,2.),(.7,3.)),'nct':((3.,15.),(-2.,2.)),'norminvgauss':((2.,5.),(-.5,.5)),'loguniform':((.2,.7),(2.,5.)),'wrapcauchy':((.1,.85),),'tukeylambda':((-.2,.3),),'ksone':((2.,15.),)}
    # ksone/erlang are not continuous in their shape parameter; avoid sampling them as such.
    for name in native:
        if name in ('ksone','erlang','gilbrat','gumbel_r','invgamma','pareto'):
            excluded(name,'duplicate, unavailable alias, or discrete shape domain'); continue
        d=getattr(stats,name,None)
        if not isinstance(d,stats.rv_continuous):
            excluded(name,"unavailable continuous distribution"); continue
        names=tuple(s.strip() for s in (d.shapes or '').split(',') if s.strip())
        bounds=special_bounds.get(name,tuple((.7,3.) for _ in names))
        f=Family('scipy_'+name,names,bounds,d,'scipy-native',f'https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.{name}.html')
        try:
            if not passed(f,3,13): continue
        except Exception as exc:
            excluded(f.name,str(exc)); continue
        cat[f.name]=f
    baselines=list(cat.values())
    sources={'beta':'https://doi.org/10.1080/00949650108812129','kumaraswamy':'https://doi.org/10.1080/00949650903530745','power':'https://doi.org/10.1007/BF00967766'}
    for base in baselines:
        if base.group in ('synthetic','generated'): continue
        # 3 generator constructions per validated baseline; aliases/overlap are expected.
        for kind in ('beta','kumaraswamy','power'):
            p=len(base.names); names=tuple('base_'+x for x in base.names)+(('gen_a',) if kind=='power' else ('gen_a','gen_b'))
            bounds=base.bounds+((.7,2.5),)*(1 if kind=='power' else 2)
            def factory(*args,_base=base,_p=p,_kind=kind): return Generated(_base.distribution(args[:_p]),_kind,*args[_p:])
            f=Family(kind+'_g__'+base.name,names,bounds,factory,'generated-construction',sources[kind]+' ; baseline: '+base.source)
            try:
                if not passed(f,2,17): continue
            except Exception as exc:
                excluded(f.name,str(exc)); continue
            cat[f.name]=f
    return cat

def catalogue_records(cat):
    return [{'id':f.name,'group':f.group,'parameter_bounds':dict(zip(f.names,f.bounds)), 'source':f.source,'status':'catalogue entry; screening depends on build mode and selected parameters; not a mathematical proof or independent published family'} for f in cat.values()]
