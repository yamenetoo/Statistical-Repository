"""Certify finite-library separation using exact rational outward rounding."""
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path
import json
import numpy as np
from monte_carlo import candidates
from separation import TRUE, M, evaluate, label

B = 2**100
ROOT = Path(__file__).resolve().parents[1]
LO = Q('0.024491818566')
HI = Q('0.024526193567')

def rounded(x, upper):
    n, d = (x*B).as_integer_ratio()
    return Q(-((-n)//d) if upper else n//d, B)

def pow_bound(x, a, upper):
    twice = int(2*a)
    assert twice == 2*a and 2 <= twice <= 5
    value = x**(twice//2)
    if twice % 2:
        m = isqrt(x.numerator*B*B//x.denominator)
        value *= Q(m+int(upper), B)
    return min(Q(1), max(Q(0), rounded(value, upper)))

def interval(word, x):
    lo = hi = x
    for t, a in word:
        if t == 'P':
            lo, hi = pow_bound(lo,a,False), pow_bound(hi,a,True)
        else:
            lo, hi = 1-pow_bound(1-lo,a,True), 1-pow_bound(1-hi,a,False)
    return lo, hi

def diff_bounds(w,x):
    a,b = interval(TRUE,x)
    c,d = interval(w,x)
    return max(Q(0),a-d,c-b), max(abs(a-d),abs(b-c))

def log_upper(x, terms=80):
    z=(x-1)/(x+1)
    assert 0<z<1
    return 2*(sum(z**(2*k+1)/Q(2*k+1) for k in range(terms))
              + z**(2*terms+1)/(Q(2*terms+1)*(1-z*z)))

def main():
    u = np.linspace(0,1,M+1)
    with np.errstate(divide='ignore'):
        target = evaluate(u,TRUE)
        words = [w for w in candidates() if len(w)<len(TRUE)]
        witnesses=[]
        for w in words:
            j=int(np.argmax(np.abs(target-evaluate(u,w))))
            lo,_ = diff_bounds(w,Q(j,M))
            assert lo > LO
            witnesses.append((w,lo,j))
    w = (('P',2.5),('S',2.5))
    assert all(lo > HI for ww,lo,_ in witnesses if ww!=w)
    L = Q(str(prod(a for _,a in TRUE))) + Q(str(prod(a for _,a in w)))
    pending=[(Q(0),Q(1))]; nodes=0
    while pending:
        a,b=pending.pop(); m=(a+b)/2; nodes+=1
        _,upper=diff_bounds(w,m)
        if upper+L*(b-a)/2 > HI:
            assert b-a > Q(1,2**40)
            pending.extend([(a,m),(m,b)])
    # log(40)=5*log(2)+log(5/4), each series bounded above exactly.
    log40=5*log_upper(Q(2))+log_upper(Q(5,4))
    assert 12300*LO**2 > 2*log40
    report={'candidate_count':len(words),'unique_closest':label(w),
            'certified_delta_lower':str(float(LO)), 'certified_delta_upper':str(float(HI)),
            'subdivision_nodes':nodes,'sufficient_n':12300,'alpha':'0.05',
            'arithmetic':'exact rational intervals with 2^-100 outward rounding',
            'witnesses':[{'candidate':label(ww),'mesh_index':j,'mesh_denominator':M,
                          'lower_rational':str(lo)} for ww,lo,j in witnesses]}
    (ROOT/'results'/'separation_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
    print({k:v for k,v in report.items() if k!='witnesses'})
if __name__=='__main__': main()
