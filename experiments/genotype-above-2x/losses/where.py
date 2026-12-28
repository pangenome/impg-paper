#!/usr/bin/env python3
"""Questions 1, 3 and 5: where the rule is wrong and Locityper or COSIGT is right, how the gain is spread, and the gain against the oracle. Usage: where.py PROCESSES
tables/recount.tsv        haplotypes over QV 33 and very wrong ones (QV up to 17 or no call) of every program and rule, all, tune, hold, under and over 12 kb
tables/where.regions.tsv  per test, rule and region: sample-regions right and wrong against Locityper, COSIGT and the present impg. tables/where.sum.tsv: the sums
tables/gain.tsv           regions that gain and lose, gain without the five best regions, regions that hold half of the gain, people that gain and lose
tables/oracle.tsv         best of FastGA and SYNG for every person and region, and the best pair of the panel, against the rule"""
import collections, statistics, sys, time
from concurrent.futures import ProcessPoolExecutor
from base import *
def test(t):
    T, Q, N, gene, target = scored(t); P = part(t); K = sorted(T, key=lambda k: (order(k[1]), k[0])); by = collections.defaultdict(list); O = collections.defaultdict(list); [by[k[1]].append(k) for k in K]; miss = {p: sum(k not in Q[p] for k in K) for p in Q}
    nan = {p: sum(v is not None and v[0] + v[1] != v[0] + v[1] for v in Q[p].values()) for p in Q}; O['log'].append(f'{t}: {len(K)} sample-regions, {len(by)} regions, {len({k[0] for k in K})} people, haplotypes with a panel sequence over QV 33 {sum(target.values())} of {2 * len(K)}, sample-regions by target {dict(collections.Counter(target.values()))}, keys without a row {miss}, calls without a QV {nan}')
    q = {p: {k: Q[p].get(k) for k in K} for p in Q}
    for name, R in (('all', set(P)), *((x, {r for r in P if P[r] == x}) for x in ('tune', 'hold')), ('under_12kb', {r for r in P if kb(r) < 12}), ('over_12kb', {r for r in P if kb(r) >= 12})):
        for p in q: k = [k for k in K if k[1] in R]; O['recount'].append((t, name, p, len(R), 2 * len(k), sum(hi(q[p][x]) for x in k), sum(lo(q[p][x]) for x in k), sum(x is None for x in (q[p][y] for y in k))))
    right = {p: {k: hi(q[p][k]) >= target[k] for k in K} for p in q}; diff = lambda a, b, ks: (sum(right[a][k] and not right[b][k] for k in ks), sum(right[b][k] and not right[a][k] for k in ks))
    for rule, (_, now) in RULE.items():
        for r, ks in [*by.items(), (None, K)]:
            both = sum((right['locityper'][k] or right['cosigt'][k]) and not right[rule][k] for k in ks); v = (*diff('locityper', rule, ks), *diff('cosigt', rule, ks), both, *diff(now, rule, ks)); h = [sum(hi(q[p][k]) for k in ks) for p in ('locityper', 'cosigt', now, rule)]; n = [sum(right[p][k] for k in ks) for p in ('locityper', 'cosigt', now, rule)]
            O['regions' if r else 'sum'].append((t, rule, *((r, gene[r], f'{kb(r):.1f}', P[r]) if r else (len(by),)), len(ks), *n, *v, *h))
        for ref in (now, 'locityper', 'cosigt'):
            g = {r: sum(hi(q[rule][k]) - hi(q[ref][k]) for k in ks) for r, ks in by.items()}; s = sorted(g.items(), key=lambda x: -x[1]); up = sum(v for v in g.values() if v > 0); c = half = 0
            for _, v in s:
                if c < up / 2: c += v; half += 1
            who = collections.Counter(); [who.update({k[0]: hi(q[rule][k]) - hi(q[ref][k])}) for k in K]; people = [who[x] for x in sorted({k[0] for k in K})]; net = sum(g.values())
            O['gain'].append((t, rule, ref, len(g), sum(v > 0 for v in g.values()), sum(v < 0 for v in g.values()), sum(v == 0 for v in g.values()), up, net - up, net, net - sum(v for _, v in s[:5]), half, sum(v > 0 for v in people), sum(v < 0 for v in people), ', '.join(f'{gene[r]} {v:+d}' for r, v in s[:5]), ', '.join(f'{gene[r]} {v:+d}' for r, v in s[::-1][:5] if v < 0)))
    tot = lambda f: sum(f(k) for k in K); o = {'oracle_today_fastga_syng': tot(lambda k: max(hi(q['fastga'][k]), hi(q['syng'][k]))), 'oracle_today_five_programs': tot(lambda k: max(hi(q[p][k]) for p in METHOD)), 'oracle_rule_fastga_syng': tot(lambda k: max(hi(q['rule.impgd'][k]), hi(q['rule.syng'][k]))), 'oracle_rule_fastga_locityper': tot(lambda k: max(hi(q['rule.impgd'][k]), hi(q['locityper'][k])))}; top = sum(target.values())
    for rule, (_, now) in RULE.items(): a, b = tot(lambda k: hi(q[now][k])), tot(lambda k: hi(q[rule][k])); x = o['oracle_today_fastga_syng']; O['oracle'].append((t, rule, 2 * len(K), a, b, x, top, b - a, x - a, f'{100 * (b - a) / (x - a):.1f}' if x > a else 'NA', top - a, f'{100 * (b - a) / (top - a):.1f}', *list(o.values())[1:]))
    return O
C = ('locityper_right', 'cosigt_right', 'today_right', 'rule_right', 'locityper_right_rule_wrong', 'rule_right_locityper_wrong', 'cosigt_right_rule_wrong', 'rule_right_cosigt_wrong', 'one_of_the_two_right_rule_wrong', 'today_right_rule_wrong', 'rule_right_today_wrong', 'hap_locityper', 'hap_cosigt', 'hap_today', 'hap_rule')
H = {'recount': ('test', 'regions', 'program', 'n_regions', 'haplotypes', 'over_33', 'very_wrong_or_no_call', 'no_call_sample_regions'), 'regions': ('test', 'rule', 'region', 'gene', 'kb', 'part', 'sample_regions', *C), 'sum': ('test', 'rule', 'regions', 'sample_regions', *C),
     'gain': ('test', 'rule', 'against', 'regions', 'regions_gain', 'regions_lose', 'regions_equal', 'haplotypes_won', 'haplotypes_lost', 'net', 'net_without_the_five_best_regions', 'regions_with_half_of_the_won', 'people_gain', 'people_lose', 'five_best', 'five_worst'),
     'oracle': ('test', 'rule', 'haplotypes', 'today', 'rule_right', 'oracle_today_fastga_syng', 'best_pair_of_the_panel', 'gain', 'possible_gain_oracle', 'percent_of_the_oracle_gain', 'possible_gain_panel', 'percent_of_the_panel_gain', 'oracle_today_five_programs', 'oracle_rule_fastga_syng', 'oracle_rule_fastga_locityper')}
if __name__ == '__main__':
    t0 = time.time(); print('start', time.strftime('%F %T %Z'), flush=True); R = collections.defaultdict(list)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o in ex.map(test, TESTS): print(*o.pop('log'), sep='\n', flush=True); [R[k].extend(v) for k, v in o.items()]
    for k, n in (('recount', 'recount'), ('regions', 'where.regions'), ('sum', 'where.sum'), ('gain', 'gain'), ('oracle', 'oracle')):
        with open(f'{ME}/tables/{n}.tsv', 'w') as f: print(*H[k], sep='\t', file=f); [print(*x, sep='\t', file=f) for x in R[k]]
        print(n, len(R[k]), 'rows', flush=True)
    print('end', time.strftime('%F %T %Z'), f'{time.time() - t0:.0f} s')
