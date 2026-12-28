#!/usr/bin/env python3
"""First look: which score of the hidden features orders the pairs of equal score best? Usage: v1.py PROCESSES INPUT..."""
import sys, numpy as np, lab, ties as k
def variants(R, t):
    base = R.base(t)[0]; al = R.car > 0; one = np.ones(len(R.w)); node = R.isnode; hid = ~R.kept; L = R.length; o = []
    f = lambda key, keep, w=None: R.cos(t, keep, w, key=key)[0]
    A = {'cosine all nodes and edges': f('a', al), 'cosine all nodes': f('b', al & node), 'cosine all nodes weight 1': f('c', al & node, one), 'cosine all nodes weight length': f('d', al & node, L), 'cosine all nodes weight ln x length': f('e', al & node, L * R.w), 'cosine hidden': f('f', hid), 'cosine hidden nodes': f('g', hid & node), 'cosine hidden nodes weight length': f('h', hid & node, L), 'cosine hidden edges': f('hh', hid & ~node)}
    o += [('ties: ' + n, lab.lex(R, t, base, s)) for n, s in A.items()]
    d = lab.depth(R, t)[:, None]
    for name, F in (('hidden nodes', np.flatnonzero(hid & node & (R.M.max(0) > 0))), ('all nodes', np.flatnonzero(node & (R.M.max(0) > 0)))):
        T = lab.Tab(R, F); x = R.X[t][:, F]; l = L[F] / 150
        for e in (.01, .05, .2):
            LL = T(lambda i, c: l[i] * (x[:, i] * np.log(d * (c + e)) - d * (c + e))); o.append((f'ties: Poisson {name} background {e}', lab.lex(R, t, base, LL)))
        SQ = T(lambda i, c: -l[i] * (x[:, i] - d * c) ** 2 / (d * np.maximum(c, .5))); o.append((f'ties: squares {name}', lab.lex(R, t, base, SQ)))
        tot = x @ (l * 150); LE = R.M[:, F] @ (l * 150); ex = d * (LE[R.i] + LE[R.j])[None]; o.append((f'ties: total bases {name}', lab.lex(R, t, base, -np.abs(tot[:, None] - ex))))
    for a in (.001, .01, .03, .1, .3, 1): w = R.w * np.where(R.kept, 1, a); o.append((f'soft mask {a}', R.pick(f(f's{a}', al, w), R.prior(t))))
    return o
if __name__ == '__main__': import v1; lab.report(lab.run(v1.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/v1.{"syng" if sys.argv[2:] == ["syng"] else "graph"}.tsv')
