# The fixed rules and the present impg, for the test without the own sequences on the hold regions
F = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3) + F; s = dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5))
J = [('present FastGA', 'impgd', None), ('present wfmash', 'impgw', None), ('present SYNG', 'syng', None), ('u', 'syng', dict(s, keep='uni')), ('r', 'syng', dict(s, keep='rep', free=LOW)), ('g', 'impgd', dict(eps=.01, r=5, w=.5, cap=4)), ('m', 'impgd', dict(eps=.03, r=5, w=.5, cap=4, keep='masked'))]
C = [[(1, 'u'), (1, 'r'), (2, 'g'), (.5, 'm')], [(1, 'u'), (1, 'r')], [(1, 'present FastGA'), (1, 'present SYNG')]]; E = [(0, 12, ('slow', 1)), (1, 6, ('slow', 60, 'syng'))]
