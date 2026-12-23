import math

def dkw_test(n,delta=.05,alpha=.05,*,certified_lower=None):
    """A certified lower bound to the exact infimum is required for a valid rejection."""
    if n<1 or not 0<alpha<1 or not 0<=delta<=1: raise ValueError('invalid inputs')
    margin=math.sqrt(math.log(2/alpha)/(2*n)); threshold=delta+margin
    if certified_lower is not None and not 0<=certified_lower<=1: raise ValueError('invalid lower bound')
    return {'threshold':threshold,'margin':margin,'reject':None if certified_lower is None else certified_lower>threshold,'assumptions':'iid complete data; user must supply mathematically certified lower bound for empirical distance to entire reference set'}

def sufficient_n(gap,alpha=.05,beta=.2):
    if not 0<gap<=1 or not 0<alpha<1 or not 0<beta<1: raise ValueError('invalid inputs')
    return math.floor((math.sqrt(math.log(2/alpha))+math.sqrt(math.log(2/beta)))**2/(2*gap**2))+1
