#!/usr/bin/env python3
"""Soft mask with one weight for hidden nodes and one for hidden edges, ties by the hidden edges, and the present score without the nodes. Usage: v2.py PROCESSES INPUT..."""
import sys, numpy as np, lab, ties as k
def variants(R, t):
    base = R.base(t)[0]; al = R.car > 0; node = R.isnode; hid = ~R.kept; o = []
    f = lambda key, keep, w=None: R.cos(t, keep, w, key=key)[0]; he = f('he', hid & ~node)
    for a in (0, .001, .003, .01, .03, .1, .3, 1):
        for b in (0, .003, .01, .03, .1, .2, .3, .5, 1):
            w = R.w * np.where(R.kept, 1, np.where(node, a, b)); S = f(f's{a},{b}', al, w); o.append((f'hidden nodes {a} edges {b}', R.pick(S, R.prior(t)))); 
            if a == 0: o.append((f'hidden nodes {a} edges {b}, ties by hidden edges', lab.lex(R, t, S, he)))
    o.append(('used edges only', R.pick(f('ue', R.kept & ~node), R.prior(t)))); o.append(('all edges only', R.pick(f('ae', ~node), R.prior(t)))); o.append(('used edges only, ties by hidden edges', lab.lex(R, t, f('ue', R.kept & ~node), he)))
    return o
if __name__ == '__main__': import v2; lab.report(lab.run(v2.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/v2.{"syng" if sys.argv[2:] == ["syng"] else "graph"}.tsv')
