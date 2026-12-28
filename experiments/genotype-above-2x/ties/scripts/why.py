#!/usr/bin/env python3
"""Which part of the likelihood of the mate pairs does the work (tune): the reads that touch a hidden node or not, the mates that no candidate holds, the copies with the number of words, single reads instead of pairs. Same group (within 0.1), E 0.05, Q 0.5.
Usage: why.py PROCESSES INPUT..."""
import sys, numpy as np, lab, ties as k
from wread import Words, SWords
def variants(R, t):
    sy = R.inp == 'syng'
    if not hasattr(R, 'wd'): R.wd = (SWords if sy else Words)(R)
    W = R.wd; base = R.base(t)[0]; g = W.G // 2; D = 2 if sy else .1; p = 0 if sy else .3; h = np.r_[np.ones(g), np.full(g, .5 if sy else 1)]; S1, S0, S2, S3, n = W.sums(t, 'pairs', wc=(1, p, p)); r = W.rho(t, 'pairs')[:, None]; l = np.log(.05); o = []
    def f(w, a=1, b=1, c=1): x = lambda y: np.tensordot(w, y, 1); return a * x(S1) + b * x(2 * S0 + S2) * l - c * .5 * r * x(W.words)[None]
    use, hid = h * np.r_[np.ones(g), np.zeros(g)], h * np.r_[np.zeros(g), np.ones(g)]
    for n1, d in (('near ties', D), ('ties', 1e-10)):
        for name, S in {'all parts': f(h), 'only mate pairs and words without a hidden node': f(use), 'only mate pairs and words with a hidden node': f(hid), 'only the mates that no candidate holds': f(h, 0, 1, 0), 'only copies and number of words': f(h, 1, 0, 1), 'without the number of words': f(h, 1, 1, 0), 'without the copies and the number of words of mate pairs with a hidden node': f(use) + f(hid, 0, 1, 0)}.items(): o.append((f'{n1}: {name}', lab.lex(R, t, base, S, d)))
    x = W.sums(t, 'reads', wc=(1, p, p)); y = lambda a: np.tensordot(h, a, 1); S = y(x[0]) + y(x[1]) * l - .5 * W.rho(t)[:, None] * y(W.words)[None]; o.append(('near ties: single reads', lab.lex(R, t, base, S, D))); return o
if __name__ == '__main__': import why; lab.report(lab.run(why.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/why.tsv')
