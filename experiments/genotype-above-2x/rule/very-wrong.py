"""Person-regions where the rule has more haplotypes with QV up to 17 than impg today, and the reverse: total length of the called pairs against the two true sequences. Usage: very-wrong.py NAME=INPUT=TEST=CALLS.tsv ..."""
import csv, statistics as s, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); import count as c
h = c.h; lo = lambda v: 2 if v is None else sum(x <= 17 for x in v); n = lambda x: (lambda q: q[2] - q[1])(h.split(x))
print('test', 'rule', 'group', 'person_regions', 'regions', 'more_haplotypes_to_17', 'median_bases_new_minus_true', 'median_bases_today_minus_true', 'new_over_1kb_longer_than_true', 'new_over_1kb_shorter_than_true', 'today_over_1kb_longer', 'today_over_1kb_shorter', sep='\t')
for a in sys.argv[1:]:
    r, p, t, f = a.split('='); D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f), delimiter='\t')}; T = h.truth(t); q, _ = c.score(t, {k: D[k] for k in T}); S, N = c.stored(t)[p], h.stored(t)[p]
    for g, w in (('rule worse', 1), ('rule better', -1)):
        K = [k for k in T if S.get(k) and N.get(k) and (lo(q[k]) - lo(S[k])) * w > 0]; d = [(sum(map(n, D[k])) - sum(map(n, T[k])), sum(map(n, N[k][:2])) - sum(map(n, T[k]))) for k in K]
        print(t, r, g, len(K), len({k[1] for k in K}), sum(abs(lo(q[k]) - lo(S[k])) for k in K), int(s.median(x[0] for x in d)), int(s.median(x[1] for x in d)), sum(x[0] > 1000 for x in d), sum(x[0] < -1000 for x in d), sum(x[1] > 1000 for x in d), sum(x[1] < -1000 for x in d), sep='\t', flush=True)
