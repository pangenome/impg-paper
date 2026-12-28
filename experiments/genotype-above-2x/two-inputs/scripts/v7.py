F = (.45, .65, .85, 1., 1.25)
J = [('dcos', 'impgd', None), ('wcos', 'impgw', None), ('scos', 'syng', None)]
J += [(f's{e}c{c}', 'syng', dict(eps=e, r=5, w=.5, free=F, cap=c)) for e in (.001, .01) for c in (0, 2, 4, 8, 16, 32)]
J += [(f'd{e}c{c}', 'impgd', dict(eps=e, r=5, w=.5, cap=c)) for e in (.01, .03) for c in (0, 2, 4, 8, 16, 32)]
C = [[(1, 'dcos'), (1, 'scos')], [(1, 'wcos'), (1, 'scos')]] + [[(1, f's{e}c{a}'), (l, f'd{g}c{b}')] for e in (.001, .01) for g in (.01, .03) for a in (0, 4, 8, 16, 32) for b in (0, 2, 4, 8, 16, 32) for l in (1, 2)]
