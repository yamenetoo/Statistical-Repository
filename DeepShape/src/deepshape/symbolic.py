"""Proof checks for trusted SymPy expressions; no arbitrary text evaluation."""
import sympy as s

def verify_identity(candidate,reference,mapping):
    residual=s.simplify(candidate-reference.subs(mapping,simultaneous=True))
    return {'identity_verified':bool(residual==0),'residual':str(residual),'scope':'expression identity only; support and parameter domains require separate proof'}

def benchmark_proofs():
    u=s.Symbol('u',positive=True); l,a,b,r=s.symbols('lambda alpha beta rate',positive=True)
    z=(s.exp(l*u**2)-1)/(s.exp(l)-1); c=(s.exp(l*u**a)-1)/(s.exp(l)-1)
    x=s.Symbol('x',positive=True)
    p=verify_identity(1-s.exp(-a*b*x),1-s.exp(-r*x),{r:a*b})
    return {'zubair_cegp':{**verify_identity(z,c,{a:2}),'relationship':'exact containment for common baseline, positive lambda, alpha=2; CEGP contains Zubair-G','source':'https://doi.org/10.1007/s40745-019-00204-9'},'redundant_exponential':{**p,'relationship':'equivalent on positive unbounded domains; rate=alpha*beta; inverse witness alpha=rate,beta=1'},'nested_power':{**verify_identity((u**b)**a,u**r,{r:a*b}),'relationship':'equivalent for u in (0,1) and positive exponents; endpoints by continuity'}}

def discover_mapping(candidate,reference,x,candidate_parameters,reference_parameters,constants=(s.Integer(1),s.Integer(2),s.Rational(1,2)),max_trials=3000):
    """Search symbolic parameter mappings, then verify expression identity. Trusted SymPy only.
    No result is not evidence of inequivalence. Domain/support proof remains separate.
    """
    from itertools import product
    cp=tuple(candidate_parameters); rp=tuple(reference_parameters)
    terms=set(cp)|set(constants)
    for a in cp:
        terms.add(1/a); terms.add(a**2); terms.add(s.sqrt(a))
        for b in cp:
            terms.update((a*b,a/b,a+b,a-b))
    terms=sorted(terms,key=lambda a:(s.count_ops(a),str(a)))
    # Filter by generic numerical values before calling expensive symbolic simplification.
    probes=[{x:s.Rational(1,3),**{p:s.Rational(i+2,2) for i,p in enumerate(cp)}},{x:s.Rational(4,5),**{p:s.Rational(i+3,2) for i,p in enumerate(cp)}}]
    trials=0
    for vals in product(terms,repeat=len(rp)):
        if trials>=max_trials: break
        trials+=1; mapping=dict(zip(rp,vals))
        if any(v.is_positive is False for p,v in mapping.items() if p.is_positive): continue
        residual=candidate-reference.subs(mapping,simultaneous=True)
        try:
            if any(abs(complex(residual.subs(probe).evalf()))>1e-8 for probe in probes): continue
            proof=verify_identity(candidate,reference,mapping)
        except Exception: continue
        if proof['identity_verified']:
            return {**proof,'mapping':{str(k):str(v) for k,v in mapping.items()},'trials':trials,'positive_domain_proved':all(not p.is_positive or v.is_positive is True for p,v in mapping.items()),'status':'expression identity verified; verify all support/domain and coverage conditions'}
    return {'identity_verified':False,'mapping':None,'trials':trials,'status':'unresolved; finite symbolic search is incomplete'}

def nested_power_identity(exponents):
    """Exact power-generator composition on 0<u<1, with positive exponents."""
    exponents=tuple(exponents)
    if not exponents or any(a.is_positive is not True for a in exponents): raise ValueError('positive SymPy exponents required')
    u=s.Symbol('u',positive=True); expression=u
    for a in reversed(exponents): expression=expression**a
    effective=s.prod(exponents)
    residual=s.simplify(s.powdenest(expression,force=False)-u**effective)
    return {'identity_verified':bool(residual==0),'effective_exponent':str(effective),'residual':str(residual),'scope':'positive exponents and common baseline; endpoints by continuity; not a claim for arbitrary generators'}
