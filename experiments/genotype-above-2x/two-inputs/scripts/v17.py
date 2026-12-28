# Decision by expected closeness: temperature and form, on two inputs and on one
F = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3, .45, .65, .85, 1., 1.25); s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5)); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked')
J = [('u', 'syng', dict(s, keep='uni')), ('r', 'syng', dict(s, keep='rep', free=LOW)), ('g', 'impgd', g), ('m', 'impgd', m)]
C = [[(1, 'u'), (1, 'r'), (2, 'g'), (.5, 'm')], [(1, 'u'), (1, 'r')], [(2, 'g'), (.5, 'm')], [(1, 'u'), (1, 'r'), (2, 'g')]]
E = [(0, T, (k, a)) for k, a in (('slow', .5), ('slow', 1), ('slow', 2), ('slow', 4), ('root', 1), ('root', .3), ('qv', 1), ('qv', .1), ('exp', 2), ('exp', 5)) for T in (6, 12, 20, 35)] + [(c, T, ('slow', 1)) for c in (1, 2, 3) for T in (6, 12, 20)]
