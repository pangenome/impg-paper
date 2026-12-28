# Fewer parameters: Poisson, fixed depth outside of repeats, the same eps for all, and one input alone with the same options
LOW = (.1, .2, .3, .45, .65, .85, 1., 1.25); F = (.45, .65, .85, 1., 1.25); s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5)); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked')
J, C, E = [], [], []
def add(n, i, o): J.append((n, i, o)); return n
def rule(c, *T, k=('slow', 1)): C.append(c); E.extend((len(C) - 1, t, k) for t in T or (12,))
def syng(n, o, r=None): return [(1, add(f'u{n}', 'syng', dict(o, keep='uni', free=(1.,)))), (1, add(f'r{n}', 'syng', dict(o, keep='rep', free=LOW, **(r or {}))))]
full = [(1, add('u', 'syng', dict(s, keep='uni'))), (1, add('r', 'syng', dict(s, keep='rep', free=LOW)))]; rule(full + [(2, add('g', 'impgd', g)), (.5, add('m', 'impgd', m))])
p = dict(s, r=0); A = syng('.p', p); rule(A + [(2, 'g'), (.5, 'm')]); gp, mp = add('g.p', 'impgd', dict(g, r=0)), add('m.p', 'impgd', dict(m, r=0)); rule(A + [(2, gp), (.5, mp)], 8, 12, 16)
for e in (.003, .01):
    q = syng(f'.p.e{e}', dict(p, eps=e)); ge, me = add(f'g.p.e{e}', 'impgd', dict(g, r=0, eps=e)), add(f'm.p.e{e}', 'impgd', dict(m, r=0, eps=e)); rule(q + [(2, ge), (.5, me)], 8, 12, 16); rule(q + [(2, ge)]); rule(q, 6, 12); rule([(2, ge), (.5, me)], 6, 12)
    gw, mw = add(f'gw.p.e{e}', 'impgw', dict(g, r=0, eps=e)), add(f'mw.p.e{e}', 'impgw', dict(m, r=0, eps=e)); rule(q + [(2, gw), (.5, mw)], k=('slow', 1, 'impgw'))
q = syng('.p5.e3', dict(s, r=5, eps=.003)); rule(q + [(2, add('g.5.e3', 'impgd', dict(g, r=5, eps=.003))), (.5, add('m.5.e3', 'impgd', dict(m, r=5, eps=.003)))])
q = syng('.p20.e3', dict(s, r=20, eps=.003)); rule(q + [(2, add('g.20.e3', 'impgd', dict(g, r=20, eps=.003))), (.5, add('m.20.e3', 'impgd', dict(m, r=20, eps=.003)))], 8, 12, 16)
rule(full, 3, 6, 12)
