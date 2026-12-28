"""Rules to try. A rule gets the parts of one person and region (units.Reg.person) and gives a score for every pair of candidates."""
import numpy as np
def first():   # read likelihood alone, with the expected number of read pairs, and with the length profiled out
    E = (1e-4, 1e-3, .01, .03, .1, .3); F = {}
    for e in E:
        F[f'll eta {e}'] = lambda o, e=e: o['ll'][e]
        for k in (.25, .5, .75, 1, 1.25, 1.5): F[f'll eta {e} - {k} lam L'] = lambda o, e=e, k=k: o['ll'][e] - k * o['lam'] * o['L']
        for k in (.5, 1): F[f'll eta {e} - {k} n ln L'] = lambda o, e=e, k=k: o['ll'][e] - k * o['n'] * np.log(o['L'])
    return F, E, 0.
def small():   # the few rules that every fit is tried with
    E = (1e-4, 1e-3, .01, .03); F = {}
    for e in E:
        for k in (0, .5, .75, 1): F[f'll eta {e} - {k} lam L'] = lambda o, e=e, k=k: o['ll'][e] - k * o['lam'] * o['L']
    return F, E, 0.
def alpha():   # a pair of reads with edits at its best place says less
    E = tuple((e, a) for e in (1e-4, 1e-3, .01) for a in (0, .25, .5, .75, 1)); F = {}
    for e in E:
        for k in (.75, 1): F[f'll eta {e[0]} alpha {e[1]} - {k} lam L'] = lambda o, e=e, k=k: o['ll'][e] - k * o['lam'] * o['L']
    return F, E, 0.
def risk():   # choice by the expected number of good haplotypes, good = under one difference in 2,000 bases on the graph, or a soft version
    import units as u; E = ((1e-3, .25), (.01, .25)); F = {}
    for e in E:
        for k in (.75, 1):
            f = lambda o, e=e, k=k: o['ll'][e] - k * o['lam'] * o['L']; n = f'eta {e[0]} alpha {e[1]} - {k} lam L'; F[f'll {n}'] = f
            for tau in (.5, 1): F[f'risk hard tau {tau} {n}'] = lambda o, f=f, tau=tau: u.risk(f(o), (o['share'] < 1 / 2000).astype(float), tau)
            for x in (500, 1000, 2000):
                for tau in (.5, .75, 1): F[f'risk exp(-{x} share) tau {tau} {n}'] = lambda o, f=f, tau=tau, x=x: u.risk(f(o), np.exp(-o['share'] * x), tau)
    return F, E, 0.
def step():   # the rules that every fit is tried with
    import units as u; E = ((1e-3, 0), (1e-4, .25), (1e-3, .25), (.01, .25)); F = {}
    for e in E:
        for k in (.75, 1):
            f = lambda o, e=e, k=k: o['ll'][e] - k * o['lam'] * o['L']; n = f'eta {e[0]} alpha {e[1]} - {k} lam L'; F[f'll {n}'] = f; F[f'risk {n}'] = lambda o, f=f: u.risk(f(o), np.exp(-o['share'] * 1000))
    return F, E, 0.
def cap():   # one cap per group of read pairs that fit the same candidates, C = 0 is no cap and has to give back "ll - kappa lam L"
    import units as u; e = (1e-3, .25); P = [(1, 0, 0, 0)] + [(1, C, 0, m) for C in (10, 20, 40) for m in (3, 10, 20)] + [(1, 0, .01, 0), (1, 0, .02, 0), (1, 0, .05, 0), (1, 20, .02, 10)]; F = {}
    F['ll - 0.75 lam L'] = lambda o: o['ll'][e] - .75 * o['lam'] * o['L']; F['ll - 1 lam L'] = lambda o: o['ll'][e] - o['lam'] * o['L']
    for q in P: F[f'cap kappa {q[0]} C {q[1]} phi {q[2]} least {q[3]}'] = lambda o, q=q: o['cap'][(*e, *q)] if o['cap'] else o['cos']
    return F, (e,), 0., [(e, P)]
def phi():   # evidence of a group of n read pairs that fit the same candidates weighs 1 / (1 + phi n)
    import units as u; F = {}; EE = ((1e-3, .25), (1e-2, .25), (1e-3, 0)); P = [(k, 0, f, 0) for k in (.75, 1, 1.25) for f in (.02, .05, .1, .2, .5)]
    for e in EE:
        for q in P: F[f'eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: o['cap'][(*e, *q)] if o['cap'] else o['cos']
    for e in EE:
        for q in P: F[f'risk eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: u.risk(o['cap'][(*e, *q)], np.exp(-o['share'] * 1000)) if o['cap'] else o['cos']
    return F, EE, 0., [(e, P) for e in EE]
def step2():   # the rules that every fit is tried with, with the virtual pairs
    import units as u; F = {}; EE = [(e, a) for e in (1e-3, 1e-2) for a in (0, .15, .25, .4)]; P = [(.75, 0, 0, 0), (.75, 0, .1, 0), (1, 0, .1, 0)]
    for e in EE:
        for q in P: F[f'risk eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: u.risk(o['cap'][(*e, *q)], np.exp(-o['share'] * 1000)) if o['cap'] else o['cos']
    return F, EE, 0., [(e, P) for e in EE]
def cosine():   # the read score together with the cosine of impg: as a sum, or only among the pairs with a cosine close to the best
    import units as u; e = (.01, .15); q = (.75, 0, .1, 0); F = {}; f = lambda o: o['cap'][(*e, *q)] if o['cap'] else o['cos']; g = lambda o: o['ll'][e] - .75 * o['lam'] * o['L']; G = lambda o: np.exp(-o['share'] * 1000)
    F['ll - 0.75 lam L'] = g; F['groups phi 0.1'] = f; F['risk ll'] = lambda o: u.risk(g(o), G(o)); F['risk groups'] = lambda o: u.risk(f(o), G(o))
    for w in (.01, .03, .1, .3, 1, 3, 10): F[f'groups + {w} n (cos2 - 1)'] = lambda o, w=w: f(o) + w * o['n'] * (o['cos'] ** 2 - 1); F[f'risk groups + {w} n (cos2 - 1)'] = lambda o, w=w: u.risk(f(o) + w * o['n'] * (o['cos'] ** 2 - 1), G(o))
    for d in (1e-9, 1e-4, 1e-3, 3e-3, .01, .03, .1): F[f'groups among cosines within {d}'] = lambda o, d=d: np.where(o['cos'] >= o['cos'].max() * (1 - d), f(o), -1e12)
    return F, (e,), 0., [(e, [q])]
def pick():   # the last choices: background, alpha, kappa, phi, each with the choice by expected right haplotypes
    import units as u; F = {}; EE = [(e, a) for e in (3e-3, 1e-2, 3e-2) for a in (.1, .15, .2)]; P = [(k, 0, f, 0) for k in (.75, 1) for f in (0, .05, .1, .2)]
    for e in EE:
        for q in P: F[f'risk eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: u.risk(o['cap'][(*e, *q)], np.exp(-o['share'] * 1000)) if o['cap'] else o['cos']
    return F, EE, 0., [(e, P) for e in EE]
def rates():   # the models of a group of read pairs: weight, gamma rate, gate for reads of other places
    import units as u; e = (.01, .15); F = {}; P = [(.75, 0, 0, 0), (.75, 0, .1, 0)] + [(k, 0, f, 0, 2, 0) for k in (.5, .75, 1) for f in (.02, .05, .1, .2, .5)] + [(k, 0, f, 0, 1, 0) for k in (.75, 1) for f in (.02, .05, .1, .3, 1)] + [(k, 0, f, 0, m, g) for k, f, m in ((.75, 0, 0), (.75, .1, 0), (1, .1, 1)) for g in (2, 4, 8)]
    for q in P: F[f"risk {('weight', 'gamma', 'every')[q[4] if len(q) > 4 else 0]} kappa {q[0]} phi {q[2]} gate {q[5] if len(q) > 4 else 0}"] = lambda o, q=q: u.risk(o['cap'][(*e, *q)], np.exp(-o['share'] * 1000)) if o['cap'] else o['cos']
    return F, (e,), 0., [(e, P)]
RULE = (.01, .15), (.5, 0, .1, 0, 2, 0)   # eta, alpha and kappa, no cap, phi, -, every group weighs 1 / (1 + phi n), no gate
def gain(o): return np.exp(-o['share'] * 1000)
def few():   # alpha for SYNG, when foreign syncmers count
    import units as u; F = {}; EE = [(.01, a) for a in (0, .15, .3)]; P = [(k, 0, f, 0, 2, 0) for k in (.4, .75, 1) for f in (0, .1)]
    for e in EE:
        for q in P: F[f'risk eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: u.risk(o['cap'][(*e, *q)], gain(o)) if o['cap'] else o['cos']
    return F, EE, 0., [(e, P) for e in EE]
def kappa():   # the same length term for all inputs
    import units as u; e = (.01, .15); P = [(k, 0, .1, 0, 2, 0) for k in (.3, .5, .75)]; F = {f'groups kappa {q[0]}': lambda o, q=q: u.risk(o['cap'][(*e, *q)], gain(o)) if o['cap'] else o['cos'] for q in P} | {f'simple kappa {q[0]}': lambda o, k=q[0]: u.risk(o['ll'][e] - k * o['lam'] * o['L'], gain(o)) if o['cap'] else o['cos'] for q in P}
    return F, (e,), 0., [(e, P)]
def final():   # the two fixed rules, and the same without one part each
    import units as u; e, q = RULE; z = (.01, 0); F = {}; none = lambda f: lambda o: f(o) if o['cap'] else o['cos']; ll = lambda o, e=e, k=.5: o['ll'][e] - k * o['lam'] * o['L']
    F['groups'] = none(lambda o: u.risk(o['cap'][(*e, *q)], gain(o))); F['simple'] = none(lambda o: u.risk(ll(o), gain(o))); F['groups, highest score'] = none(lambda o: o['cap'][(*e, *q)]); F['simple, highest score'] = none(ll)
    F['simple, alpha 0'] = none(lambda o: u.risk(ll(o, z), gain(o))); F['simple, no length term'] = none(lambda o: u.risk(ll(o, e, 0), gain(o))); F['impg, ties by groups'] = none(lambda o: np.where(o['cos'] >= o['cos'].max() - 1e-9, o['cap'][(*e, *q)], -1e12))
    return F, (e, z), 0., [(e, [q])]
def syng():   # length term, phi and background for SYNG, with the bases per syncmer corrected
    import units as u; F = {}; EE = [(.01, 0), (.003, 0)]; P = [(k, 0, f, 0, 2, 0) for k in (.2, .3, .4, .5) for f in (.05, .1, .2)]
    for e in EE:
        for q in P if e[0] == .01 else P[3:6]: F[f'risk eta {e[0]} alpha {e[1]} kappa {q[0]} phi {q[2]}'] = lambda o, e=e, q=q: u.risk(o['cap'][(*e, *q)], gain(o)) if o['cap'] else o['cos']
    return F, EE, 0., [(e, P if e[0] == .01 else P[3:6]) for e in EE]
def fixed():   # only the two fixed rules, for the hold regions
    F, etas, a, caps = final(); return {k: F[k] for k in ('groups', 'simple')}, etas[:1], a, caps
def single():   # the rule simple without virtual pairs, for the fit with every mate alone
    import units as u; e, q = RULE; return {'simple': lambda o: u.risk(o['ll'][e] - q[0] * o['lam'] * o['L'], gain(o)) if o['n'] else o['cos']}, (e,), 0.
def rule():   # the fixed rules of the idea reads, and the pieces of the group weight
    import units as u; e, q = RULE; F = {}; P = [q, (.5, 0, 0, 0, 2, 0), (.75, 0, .1, 0, 2, 0)]
    for k in P: F[f'kappa {k[0]} phi {k[2]}'] = lambda o, k=k: u.risk(o['cap'][(*e, *k)], gain(o)) if o['cap'] else o['cos']
    return F, (e,), 0., [(e, P)]
def pieces():   # every piece of the rule removed or changed alone, background with steps of one nat
    import units as u; F = {}; base = (.01, .15, 1, 26), (.75, 0, .1, 0, 2, 0); C = {}
    def add(n, e=base[0], q=base[1], x=1000, tau=1.):
        C.setdefault(e, []); q in C[e] or C[e].append(q); F[n] = lambda o: (u.risk(o['cap'][(*e, *q)], np.exp(-o['share'] * x), tau) if x else o['cap'][(*e, *q)]) if o['cap'] else o['cos']
    k = lambda k, f=.1: (k, 0, f, 0, 2, 0); add('base: eta 0.01 alpha 0.15 kappa 0.75 phi 0.1 closeness 1000')
    for z in (0, .25, .5, 1, 1.25): add(f'kappa {z}', q=k(z))
    for z in (0, .03, .05, .2, .4): add(f'phi {z}', q=k(.75, z))
    for z in (.001, .003, .03): add(f'eta {z}', e=(z, .15, 1, 26))
    for z in (0, .05, .1, .2, .3): add(f'alpha {z}', e=(.01, z, 1, 26))
    for z in (0, 300, 500, 2000, 4000): add(f'closeness {z}', x=z)
    for z in (.5, .7): add(f'tau {z}', tau=z)
    add('kappa 1 phi 0.05', q=k(1, .05)); add('kappa 1 phi 0.2', q=k(1, .2)); add('kappa 0.5 phi 0.2', q=k(.5, .2)); add('kappa 1 phi 0', q=k(1, 0)); add('eta 0.003 alpha 0.2', e=(.003, .2, 1, 26)); add('eta 0.02 alpha 0.1', e=(.02, .1, 1, 26)); add('kappa 0.5 phi 0', q=k(.5, 0))
    return F, tuple(C), 0., list(C.items())
def few2():   # length and group weight around the best values
    import units as u; F = {}; e = (.01, .15, 1, 26); P = [(k, 0, f, 0, 2, 0) for k in (.5, .75, 1) for f in (0, .1, .2)]
    for q in P: F[f'kappa {q[0]} phi {q[2]}'] = lambda o, q=q: u.risk(o['cap'][(*e, *q)], gain(o)) if o['cap'] else o['cos']
    return F, (e,), 0., [(e, P)]
BASE = (.01, .15, 1, 26), (.5, 0, .2, 0, 2, 0)   # RULE.md
def without():   # the rule, and the rule without one piece
    import units as u; e, q = BASE; z = (.01, 0, 1, 26); C = [(e, [q, (0, 0, .2, 0, 2, 0), (.5, 0, 0, 0, 2, 0)]), (z, [q])]; g = lambda o, e=e, q=q: o['cap'][(*e, *q)]; none = lambda f: lambda o: f(o) if o['cap'] else o['cos']
    return {'the rule': none(lambda o: u.risk(g(o), gain(o))), 'without the length term (kappa 0)': none(lambda o: u.risk(g(o, q=C[0][1][1]), gain(o))), 'without the weight of groups (phi 0)': none(lambda o: u.risk(g(o, q=C[0][1][2]), gain(o))), 'background that does not grow with the cost (alpha 0)': none(lambda o: u.risk(g(o, e=z), gain(o))), 'highest score, without the expected number': none(g), 'present impg, only its ties by the rule': none(lambda o: np.where(o['cos'] >= o['cos'].max() - 1e-9, g(o), -1e12))}, (e, z), 0., C
def simple2():   # without virtual pairs: for the fit with every mate alone
    import units as u; e = BASE[0]; return {'phi 0': lambda o: u.risk(o['ll'][e] - .5 * o['lam'] * o['L'], gain(o)) if o['n'] else o['cos']}, (e,), 0.
