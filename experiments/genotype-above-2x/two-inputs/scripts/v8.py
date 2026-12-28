F = (.45, .65, .85, 1., 1.25)
J = [(f's{a}m{b}', 'syng', dict(eps=.001, r=5, w=.5, free=F, capx=a, capm=b)) for a in (4, 8, 16, 0) for b in (.5, 1, 2, 4, 0)]
J += [(f'd{a}m{b}', 'impgd', dict(eps=.01, r=5, w=.5, capx=a, capm=b)) for a in (2, 4, 8, 0) for b in (.5, 1, 2, 4, 0)]
C = [[(1, f's{a}m{b}'), (l, f'd{c}m{e}')] for a in (4, 8, 16, 0) for b in (.5, 1, 2, 4, 0) for c in (2, 4, 8, 0) for e in (.5, 1, 2, 4, 0) for l in (1, 2)]
