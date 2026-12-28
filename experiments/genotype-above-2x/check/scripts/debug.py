"""SCORE of rule.py against mine for every person of a region. Usage: debug.py GROUP TEST INPUT REGION"""
import os, sys, tempfile, numpy as np
g, t, i, r = sys.argv[1:5]; C = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/rule/scripts/final'); import rule
sys.argv = ['mine2.py', g, '1', '/tmp', 'code']; ns = {'__name__': 'm', '__file__': f'{C}/mine2.py'}; exec(compile(open(f'{C}/mine2.py').read(), f'{C}/mine2.py', 'exec'), ns); ns['HERE'] = f'{C}/five'
with tempfile.TemporaryDirectory(dir=os.environ['LOCAL']) as tmp: A = rule.Input(i, t, r, tmp)
for coded in (0, 1):
    if coded: ns['ENV']['CODED'] = '1'
    with tempfile.TemporaryDirectory(dir=os.environ['LOCAL']) as tmp: B = ns['Panel'](i, r, tmp)
    d = []; same = 0; n = 0
    for q in A.people:
        a, b = A.score(q)[0], B.score[t].get(q)
        if a is None or b is None: continue
        x = rule.call(A, a, q)[:2]; y = B.call(b, t, q); n += 1; same += sorted(x) == sorted(y); a = a - a.max(); b = b - b.max(); m = np.maximum(a, b) > -20; d.append((round(float(abs(a - b)[m].max()), 4), q))
    print(r, t, i, 'fits', 'in steps of 5%' if coded else 'exact', 'largest differences of SCORE', sorted(d)[-3:], 'median', np.median([x for x, _ in d]), 'same call', same, 'of', n, flush=True)
