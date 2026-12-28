F = (.45, .65, .85, 1., 1.25)
s = {'s1': dict(eps=.001, r=5, w=.5, free=F), 's3': dict(eps=.003, r=5, w=.5, free=F), 's10': dict(eps=.01, r=5, w=.5, free=F), 's3w1': dict(eps=.003, r=5, w=1, free=F), 's3p': dict(eps=.003, r=0, w=.5, free=F)}
J = [(n, 'syng', o) for n, o in s.items()]
for i, n in (('impgd', 'd'), ('impgw', 'w')):
    J += [(f'{n}10', i, dict(eps=.01, r=0, w=.5)), (f'{n}10r5', i, dict(eps=.01, r=5, w=.5)), (f'{n}10r20', i, dict(eps=.01, r=20, w=.5)), (f'{n}30r20', i, dict(eps=.03, r=20, w=.5)), (f'{n}10r5f', i, dict(eps=.01, r=5, w=.5, free=F)), (f'{n}cos', i, None), (f'{n}all10r5', i, dict(eps=.01, r=5, w=.5, keep='all')), (f'{n}all30r5', i, dict(eps=.03, r=5, w=.5, keep='all')), (f'{n}all30r2', i, dict(eps=.03, r=2, w=.5, keep='all')), (f'{n}m30r5', i, dict(eps=.03, r=5, w=.5, keep='masked'))]
A = (.1, .2, .3, .5, .7, 1, 1.5, 2, 3); C = []
for a in s:
    for n in 'dw':
        for g in ('10', '10r5', '10r20', '30r20', '10r5f', 'all10r5', 'all30r5', 'all30r2', 'm30r5'): C += [[(1, a), (l, n + g)] for l in A]
        C += [[(1, a), (l, n + 'cos')] for l in (3, 10, 30, 100, 300)]
C += [[(1, a), (l, 'd10r5'), (l, 'w10r5')] for a in s for l in (.1, .2, .3, .5, 1)]
