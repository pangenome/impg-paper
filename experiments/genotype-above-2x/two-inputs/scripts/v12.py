# One vector for both inputs, and weights that depend on the region (number n of features that tell the candidates apart, length)
import numpy as np
F = (.45, .65, .85, 1., 1.25); s = dict(eps=.001, r=5, w=.5, free=F, cap=8); g = dict(eps=.01, r=5, w=.5, cap=4); n = lambda i: (lambda d: max(d[f'one.{i}'][3], 1.)); ns, ng = n('syng'), n('impgd'); size = lambda d: int(d['r'].split('_')[2]) - int(d['r'].split('_')[1])
J = [('Lg', 'impgd', None), ('Ls', 'syng', None), ('s', 'syng', s), ('g', 'impgd', g)]
J += [(f'vec.{c}{".norm" if z else ""}', 'syng', dict(vec=[('syng', 1.), ('impgd', c)], scale=z)) for z in (0, 1) for c in (.3, 1., 3., 10.)]
C = [[(1, 'Lg'), (1, 'Ls')], [(1, 's'), (2, 'g')]]
C += [[((f'ng^{a}', lambda d, a=a: ng(d) ** a), 'Lg'), ((f'ns^{a}', lambda d, a=a: ns(d) ** a), 'Ls')] for a in (.25, .5, 1)]
C += [[(1, 's'), ((f'{b}(ns/ng)^{a}', lambda d, a=a, b=b: b * (ns(d) / ng(d)) ** a), 'g')] for b, a in ((1, .25), (2, .25), (1, .5), (2, .5), (.5, 1), (1, 1), (2, -.25), (4, -.25))]
C += [[(1, 's'), ((f'{b}(length/20kb)^{a}', lambda d, a=a, b=b: b * (size(d) / 20000) ** a), 'g')] for b in (1, 2, 4) for a in (-.5, -.25, .25, .5)]
C += [[(1, 's'), (b, 'g')] for b in (0, .25, .5, .75, 1, 1.5, 3, 4, 6, 10)]
