F = (.45, .65, .85, 1., 1.25)
s = dict(eps=.001, r=5, w=.5, free=F, cap=8); g = dict(eps=.01, r=5, w=.5, cap=4)
VS = {'s': s} | {f's1.{e}.{r}{"c" + str(c) if c else ""}': dict(eps=e, r=r, w=.5, free=F, nb1=1, cap=c) for e in (1e-5, 1e-4, 1e-3, 1e-2) for r in (2, 5, 10) for c in ((0,) if e != 1e-4 else (0, 8))}
VG = {'g': g} | {f'g1.{e}.{r}{"c" + str(c) if c else ""}': dict(eps=e, r=r, w=.5, nb1=1, cap=c) for e in (1e-4, 1e-3, 1e-2, 3e-2) for r in (2, 5, 20) for c in ((0,) if e != 1e-2 else (0, 4))}
J = [(n, 'syng', o) for n, o in VS.items()] + [(n, 'impgd', o) for n, o in VG.items()]
C = [[(1, n), (l, 'g')] for n in VS for l in (1, 2)] + [[(1, 's'), (l, n)] for n in VG for l in (1, 2)] + [[(1, f's1.0.0001.{a}'), (l, f'g1.{e}.{b}')] for a in (2, 5, 10) for e in (1e-3, 1e-2) for b in (5, 20) for l in (1, 2)]
