F = (.45, .65, .85, 1., 1.25)
s = dict(eps=.001, r=5, w=.5, free=F, cap=8); g = dict(eps=.01, r=5, w=.5, cap=4)
VS = {'s': s} | {f's.L{b}.{a}.r{r}{"" if f else ".fixed"}': dict(s, loc=(b, a), r=r, free=F if f else (1.,)) for b in (150, 300, 600, 1200) for a in (10, 40) for r in (5, 15) for f in (1, 0)}
VG = {'g': g} | {f'g.L{b}.{a}.r{r}': dict(g, loc=(b, a), r=r) for b in (300, 1200) for a in (10, 40) for r in (5, 20)}
J = [(n, 'syng', o) for n, o in VS.items()] + [(n, 'impgd', o) for n, o in VG.items()]
C = [[(1, n), (2, 'g')] for n in VS] + [[(1, 's'), (2, n)] for n in VG]
