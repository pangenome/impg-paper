# One change at a time around the full rule, with the decision at T = 12, and the graph from wfmash
F = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3, .45, .65, .85, 1., 1.25); s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5)); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked'); noloc = {k: v for k, v in s.items() if k != 'loc'}
J, C, E = [], [], []
def syng(n, o, low=LOW): J.extend([(f'u{n}', 'syng', dict(o, keep='uni')), (f'r{n}', 'syng', dict(o, keep='rep', free=low))]); return [(1, f'u{n}'), (1, f'r{n}')]
def rule(c, *T, k=('slow', 1)): C.append(c); E.extend((len(C) - 1, t, k) for t in T or (12,))
base = syng('', s); J += [('g', 'impgd', g), ('m', 'impgd', m), ('gw', 'impgw', g), ('mw', 'impgw', m), ('s', 'syng', s), ('s.noloc', 'syng', noloc)]; G2 = [(2, 'g'), (.5, 'm')]
rule(base + G2, 8, 10, 12, 15)
rule(base + [(2, 'gw'), (.5, 'mw')], 8, 12, 15, k=('slow', 1, 'impgw')); rule(base + [(1, 'g'), (1, 'gw'), (.25, 'm'), (.25, 'mw')]); rule(base + [(1.5, 'g'), (1.5, 'gw'), (.25, 'm'), (.25, 'mw')]); rule(base + [(3, 'gw'), (.5, 'mw')], k=('slow', 1, 'impgw'))
rule([(1, 's')] + G2); rule([(1, 's.noloc')] + G2); rule([(1, 's.noloc'), (2, 'g')]); rule(syng('.noloc', noloc) + G2); rule(base + [(2, 'g')])
for b in (1, 1.5, 3, 4): rule(base + [(b, 'g'), (.5, 'm')])
for b in (.25, 1): rule(base + [(2, 'g'), (b, 'm')])
for n, o in {'r5': dict(r=5), 'r0': dict(r=0), 'cap5': dict(cap=5), 'cap12': dict(cap=12), 'nocap': dict(cap=0), 'w0': dict(w=0), 'w1': dict(w=1), 'eps.0003': dict(eps=.0003), 'eps.003': dict(eps=.003)}.items(): rule(syng(f'.{n}', dict(s, **o)) + G2)
rule(syng('.fixed', dict(s, free=(1.,))) + G2); rule(syng('.lowfree', s, F) + G2)
for n, o in {'r20': dict(r=20), 'cap3': dict(cap=3), 'cap8': dict(cap=8), 'nocap': dict(cap=0), 'w0': dict(w=0), 'w1': dict(w=1), 'eps.003': dict(eps=.003), 'eps.03': dict(eps=.03)}.items(): J.append((f'g.{n}', 'impgd', dict(g, **o))); rule(base + [(2, f'g.{n}'), (.5, 'm')])
