# The same options for both inputs, and r and eps of the fixed rule
F = (.45, .65, .85, 1., 1.25); J, C = [], []
for e in (.001, .003, .01):
    for r in (0, 5, 20):
        for c in (4, 6, 8):
            for f in (1, 0):
                n = f'e{e}.r{r}.c{c}{".free" if f else ""}'; o = dict(eps=e, r=r, w=.5, cap=c, free=F if f else (1.,)); J += [(f's.{n}', 'syng', o), (f'g.{n}', 'impgd', o)]; C += [[(1, f's.{n}'), (b, f'g.{n}')] for b in (1, 2)]
