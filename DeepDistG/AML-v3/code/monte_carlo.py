"""Finite-grid depth experiment on probability scale (fixed continuous baseline).
Run: python code/monte_carlo.py from manuscript directory.
"""
from itertools import product
from pathlib import Path
import csv
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
SEED=20261223
R=500
GRID=(1.5,2.,2.5)
D=3
ALPHA=.05

def forward(x,t,a):
    if t=='P': return x**a
    return -np.expm1(a*np.log1p(-x))

def inverse(x,t,a):
    return forward(x,t,1/a)

def simulate(word, n, rng):
    u=rng.random((R,n))
    for t,a in reversed(word): u=inverse(u,t,a)
    return np.sort(u,axis=1)

def candidates():
    yield ()
    for d in range(1,D+1):
        for first in ('P','S'):
            types=[first if j%2==0 else ('S' if first=='P' else 'P') for j in range(d)]
            for params in product(GRID,repeat=d): yield tuple(zip(types,params))

def all_depths(x, r):
    n=x.shape[1]; hi=np.arange(1,n+1)/n; lo=np.arange(n)/n
    best=np.full((x.shape[0],D+1),np.inf)
    for w in candidates():
        v=x
        for t,a in w: v=forward(v,t,a)
        ks=np.maximum((hi-v).max(axis=1),(v-lo).max(axis=1))
        best[:,len(w)]=np.minimum(best[:,len(w)],ks)
    eligible=best<=r
    return np.where(eligible.any(axis=1),eligible.argmax(axis=1),-1)

def main():
    rng=np.random.default_rng(SEED); rows=[]
    scenarios=[('G',()),('P2',(('P',2.),)),('S2-P2',(('P',2.),('S',2.))),('P1.5-S2.5-P2',(('P',2.),('S',2.5),('P',1.5)))]
    for label,word in scenarios:
        for n in (100,500,2000):
            r=np.sqrt(np.log(2/ALPHA)/(2*n)); obs=simulate(word,n,rng)
            d=np.concatenate([all_depths(obs[i:i+50],r) for i in range(0,R,50)])
            row=dict(truth=label,true_depth=len(word),n=n,replications=R,radius=r,under=int(((d>=0)&(d<len(word))).sum()),exact=int((d==len(word)).sum()),over=int((d>len(word)).sum()),no_accept=int((d==-1).sum()),coverage=float(((d>=0)&(d<=len(word))).mean()))
            rows.append(row); print(row,flush=True)
    with (ROOT/'results'/'monte_carlo.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__': main()
