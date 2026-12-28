F = (.45, .65, .85, 1., 1.25)
J = [(f'{i}.{e}.{r}.{w}', i, dict(eps=e, r=r, w=w)) for i, E in (('impgd', (.001, .003, .01)), ('syng', (.0001, .001, .003, .01))) for e in E for r in (0, 2, 5, 10) for w in (.5, 1, 1.5)]
J += [(f'{i}.{e}.{r}.{w}.free', i, dict(eps=e, r=r, w=w, free=F)) for i, E in (('impgd', (.003, .01)), ('syng', (.001, .003, .01))) for e in E for r in (0, 5, 10) for w in (.5, 1)]
J += [(f'{i}.{e}.{r}.1.add{a}', i, dict(eps=e, r=r, w=1, add=a)) for i in ('impgd', 'syng') for e in (.001, .01) for r in (0, 5) for a in (.01, .03, .1)]
