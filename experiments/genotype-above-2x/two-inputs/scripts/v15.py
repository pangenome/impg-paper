# A depth of its own for the SYNG features in repeats
F = (.45, .65, .85, 1., 1.25); s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5)); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked')
low = {'F': F, 'low': (.1, .2, .3, .45, .65, .85, 1., 1.25), 'mid': (.2, .3, .45, .65, .85, 1., 1.25), 'low2': (.05, .1, .2, .4, .7, 1.)}
J = [('s', 'syng', s), ('s.low', 'syng', dict(s, free=low['low'])), ('g', 'impgd', g), ('m', 'impgd', m), ('uni', 'syng', dict(s, keep='uni')), ('uni.low', 'syng', dict(s, keep='uni', free=low['low']))] + [(f'rep.{n}.r{r}.c{c}', 'syng', dict(s, keep='rep', free=f, r=r, cap=c)) for n, f in low.items() for r in (5, 15) for c in (4, 8)]
R = [n for n, _, _ in J if n[:3] == 'rep']
C = [[(1, x), (2, 'g')] for x in ('s', 's.low')] + [[(1, x), (2, 'g'), (.5, 'm')] for x in ('s', 's.low')] + [[(1, 'uni'), (b, x), (2, 'g'), (.5, 'm')] for x in R for b in (.5, 1)] + [[(1, 'uni.low'), (1, 'rep.low.r15.c8'), (2, 'g'), (.5, 'm')], [(1, 'uni'), (2, 'g'), (.5, 'm')], [(1, 'uni'), (.25, 'rep.low.r15.c8'), (2, 'g'), (.5, 'm')]]
