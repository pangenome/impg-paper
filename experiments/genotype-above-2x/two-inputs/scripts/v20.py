# SYNG alone: distance between candidates from the syncmers, with several scales, and from the graph
F = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3) + F; s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5)); J = [('u', 'syng', dict(s, keep='uni')), ('r', 'syng', dict(s, keep='rep', free=LOW))]; C = [[(1, 'u'), (1, 'r')]]
E = [(0, T, (k, a, 'syng')) for k, a in (('slow', 1), ('slow', 5), ('slow', 20), ('slow', 60), ('qv', 1), ('qv', 20), ('exp', 60)) for T in (3, 6, 12)] + [(0, T, ('slow', 1, i)) for i in ('impgd', 'impgw') for T in (6, 12)]
