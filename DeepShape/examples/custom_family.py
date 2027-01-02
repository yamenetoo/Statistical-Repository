"""Define a trusted custom family and compare with known families."""
from scipy import stats
from deepshape import Family,catalogue,Engine,local_rank
custom=Family('my_exponential',('a','b'),((.5,2.),(.5,2.)),lambda a,b:stats.expon(scale=1/(a*b)))
c=catalogue(); e=Engine([c['exp_rate']],bank_size=16)
print(e.assess(custom,n=8,metric='full')['FNI_estimate'])
print(local_rank(custom,[1.2,1.3]))
