# Local depth: prior, size, cap, and with the masked graph features. Graph nodes weighted by their bases
F = (.45, .65, .85, 1., 1.25); s = dict(eps=.001, r=5, w=.5, free=F, cap=8); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked')
S = {f's.L{b}.p{a}.r{r}.c{c}': dict(s, loc=(b, a), r=r, cap=c) for b in (300,) for a in (3, 5, 10, 20) for r in (5, 15) for c in (6, 8, 12)}
S |= {f's.L{b}.p5.r15.c8': dict(s, loc=(b, 5), r=15) for b in (150, 600)} | {f's.L300.p5.r15.{n}': dict(s, loc=(300, 5), r=15, **o) for n, o in dict(x16m8=dict(cap=0, capx=16, capm=8), x8m4=dict(cap=0, capx=8, capm=4), x12m6=dict(cap=0, capx=12, capm=6), e0003=dict(eps=.0003), e003=dict(eps=.003), w1=dict(w=1), w25=dict(w=.25), min1=dict(min=.1), min3=dict(min=.3), max1=dict(max=1.)).items()}
Q = {'g': g, 'g.lw.25': dict(g, lw=.25), 'g.lw.5': dict(g, lw=.5), 'g.L300.p5.r20': dict(g, loc=(300, 5), r=20), 'm': m, 'm.L300.p5': dict(m, loc=(300, 5)), 'm.L300.p5.r20': dict(m, loc=(300, 5), r=20), 'm.L300.p5.r20.e01': dict(m, loc=(300, 5), r=20, eps=.01)}
J = [('s', 'syng', s)] + [(n, 'syng', o) for n, o in S.items()] + [(n, 'impgd', o) for n, o in Q.items()]
b = 's.L300.p5.r15.c8'
C = [[(1, 's'), (2, 'g')], [(1, 's'), (2, 'g'), (.5, 'm')]] + [[(1, n), (2, 'g')] for n in S] + [[(1, b), (2, q)] for q in Q if q[0] == 'g'] + [[(1, b), (2, 'g'), (c, q)] for q in Q if q[0] == 'm' for c in (.3, .5, 1)] + [[(1, x), (2, 'g'), (.5, 'm')] for x in ('s.L300.p10.r5.c8', 's.L300.p10.r15.c8', 's.L300.p5.r5.c8')]
