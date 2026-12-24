"""Finite-library separation with a mesh error bound (up to floating-point rounding)."""
from pathlib import Path
import csv
import math
import numpy as np
from monte_carlo import candidates, forward
ROOT = Path(__file__).resolve().parents[1]
TRUE = (('P', 2.), ('S', 2.5), ('P', 1.5))
M = 200000
ALPHA = .05

def evaluate(u, word):
    for t, a in word:
        u = forward(u, t, a)
    return u

def label(word):
    return '-'.join(f'{t}{a:g}' for t,a in reversed(word)) or 'I'

def main():
    u = np.linspace(0., 1., M+1)
    with np.errstate(divide='ignore'):
        target = evaluate(u, TRUE)
        rows = []
        for w in candidates():
            if len(w) >= len(TRUE):
                continue
            grid_distance = float(np.max(np.abs(target - evaluate(u,w))))
            lipschitz = math.prod(a for _,a in TRUE) + math.prod(a for _,a in w)
            rows.append(dict(candidate=label(w), depth=len(w), grid_distance=grid_distance,
                             mesh_upper=grid_distance+lipschitz/(2*M)))
    rows.sort(key=lambda r:r['grid_distance'])
    lower = min(r['grid_distance'] for r in rows)
    upper = min(r['mesh_upper'] for r in rows)
    assert rows[0]['mesh_upper'] < rows[1]['grid_distance']
    with (ROOT/'results'/'separation.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    print(f'Candidates: {len(rows)}; closest: {rows[0]["candidate"]}; mesh bracket [{lower:.12g}, {upper:.12g}]')
    print(f'Sufficient integer sample size based on mesh lower bound: {math.floor(2*math.log(2/ALPHA)/lower**2)+1}')
if __name__ == '__main__':
    main()
