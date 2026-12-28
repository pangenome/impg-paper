# four rules of v7 and v9 again, to compare the numba code with the first code
F = (.45, .65, .85, 1., 1.25)
J = [('s', 'syng', dict(eps=.001, r=5, w=.5, free=F, cap=8)), ('g', 'impgd', dict(eps=.01, r=5, w=.5, cap=4)), ('s0', 'syng', dict(eps=.001, r=5, w=.5, free=F)), ('g0', 'impgd', dict(eps=.01, r=5, w=.5)), ('s1', 'syng', dict(eps=1e-4, r=5, w=.5, free=F, nb1=1, cap=8))]
C = [[(1, 's'), (2, 'g')], [(1, 's0'), (2, 'g0')]]
