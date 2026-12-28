#!/usr/bin/env python3
"""Soft mask by the reason why a node is hidden (low complexity only, number of copies), by the value of the complexity, and for nodes and edges apart. An edge takes the smaller weight of its two nodes, times E. Usage: v9.py PROCESSES INPUT..."""
import re, sys, numpy as np, lab, ties as k
def ends(R):   # the two nodes of every edge, as places in the features
    nn = int(R.isnode.sum()); at = {str(x): i for i, x in enumerate(R.keys[:nn])}; return nn, np.array([[at[y] for y in re.findall(r'\d+', str(x))] for x in R.keys[nn:]]).reshape(-1, 2)
def weights(R, node, E=1, hidden=None):   # node: weight of every node, hidden nodes of impg by default
    nn, e = R.ends; v = node[e].min(1); return np.r_[node, np.where(v < 1, v * E, 1)]
def variants(R, t):
    if not hasattr(R, 'ends'): R.ends = ends(R); R.cx = np.load(f'{k.O}/data/complexity/{R.inp}/{R.r}.npy')
    nn, e = R.ends; al = R.car > 0; o = []; low, cop = R.low, R.copy
    assert ((low | cop) == ~R.kept[:nn]).all()
    add = lambda name, key, w: o.append((name, R.pick(R.cos(t, al & (w > 0), R.w * w, key=key)[0], R.prior(t))))
    for a in (0, .01, .03, .1, .3, 1):
        for b in (0, .01, .03, .1, .3, 1):
            w = np.ones(nn); w[low] = a; w[cop] = np.where(low[cop], min(a, b), b); add(f'nodes and edges: low complexity {a}, copies {b}', f'r{a},{b}', weights(R, w)); u = weights(R, w); u[:nn][low | cop] = 0; add(f'edges only: low complexity {a}, copies {b}', f'e{a},{b}', u)
    for x in (.3, .5, .7, .8, .9, .95, .98):   # impg hides nodes under 1
        for c in (0, 1): w = np.where((R.cx < x) | (cop & (c == 0)), 0, 1.); add(f'hidden under complexity {x}, copies {"hidden" if c == 0 else "used"}', f'c{x},{c}', weights(R, w))
    for p in (2, 4, 8, 16, 32, 64):
        for c in (0, 1): w = np.where(cop & (c == 0), 0, R.cx.astype('f8') ** p); add(f'weight complexity ^ {p}, copies {"hidden" if c == 0 else "used"}', f'p{p},{c}', weights(R, w)); u = weights(R, w); u[:nn][low | cop] = 0; add(f'edges only: weight complexity ^ {p}, copies {"hidden" if c == 0 else "used"}', f'q{p},{c}', u)
    return o
if __name__ == '__main__': import v9; lab.report(lab.run(v9.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/v9.tsv')
