# Rules of two.py. terms = (weight, input, features, options of the log likelihood), T = temperature of the decision (0 = the pair with the highest score), close = input that gives the distance between two candidates, e0 = distance with closeness 1/2 as a multiple of 10^-3.3 (on SYNG one changed base moves about 60 bases of syncmers)
FREE = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3) + FREE
def full(graph, syng=1): return [(1, 'syng', 'unique', dict(eps=.001, r=15, cap=8, free=FREE)), (1, 'syng', 'repeat', dict(eps=.001, r=15, cap=8, free=LOW))] * syng + ([(2, graph, 'kept', dict(eps=.01, r=5, cap=4)), (.5, graph, 'masked', dict(eps=.03, r=5, cap=4))] if graph else [])
RULES = {'two': dict(terms=full('impgd'), T=12, close='impgd'), 'two.wfmash': dict(terms=full('impgw'), T=12, close='impgw'),
         'one.syng': dict(terms=full(None), T=6, close='syng', e0=60), 'cosines': dict(terms=[(1, 'impgd', 'cosine', {}), (1, 'syng', 'cosine', {})], T=0, close=None)}
