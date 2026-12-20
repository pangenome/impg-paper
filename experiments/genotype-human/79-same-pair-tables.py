#!/usr/bin/env python3
"""Same-pair analysis: per row of 78-same-pair-list.py, read the full rankings of 78-same-pair-rank.sh (none and sqrt-idf) and report
the rank and cosine of the cosigt.fair pair, the gap to the top pair, the size of the top tie group (cosine within 1e-10 of the top),
and a category from the QVs (QV > 33 = high quality). Checks that each rerun's rank 1 equals the stored call.
Usage: 79-same-pair-tables.py LIST.tsv RANK_DIR OUT.tsv"""
import csv, gzip, sys, time, collections, statistics as st
lst, rd, out = sys.argv[1:4]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 79-same-pair-tables: {m}', file=sys.stderr, flush=True)
key = lambda h: ','.join(sorted(h.split(',')))
nh = lambda q: sum(float(x) > 33 for x in q.split(','))
def ranking(t, r, s, v):
    rows = [l.rstrip('\n').split('\t') for l in gzip.open(f'{rd}/{t}/{r}.{s}.{v}.tsv.gz', 'rt') if not l.startswith('rank')]
    return [(int(a), float(b), key(c)) for a, b, c in rows]
res, bad = [], 0
for x in csv.DictReader(open(lst), delimiter='\t'):
    t, r, s = x['tool'], x['region'], x['sample']
    row = dict(x)
    for v, mine in (('none', 'none_pair'), ('sqrt-idf', 'sqrt_pair')):
        rk = ranking(t, r, s, v); top = rk[0][1]; pos = {p: (i, sim) for i, sim, p in rk}
        if rk[0][2] != x[mine]: bad += 1; log(f'rank 1 differs from the stored call: {t} {r} {s} {v}: {rk[0][2]} vs {x[mine]}')
        c = pos.get(x['cosigt_pair'], (None, float('nan')))
        row.update({f'{v}.pairs': len(rk), f'{v}.top_cos': top, f'{v}.cosigt_rank': c[0], f'{v}.cosigt_cos': c[1],
                    f'{v}.rel_gap': (top - c[1]) / top if top else float('nan'), f'{v}.top_ties': sum(abs(sim - top) <= 1e-10 for _, sim, _ in rk)})
    hs, hc, h0 = nh(x['sqrt_qv']), nh(x['cosigt_qv']), nh(x['none_qv'])
    row['category'] = ('both_hq' if hs == hc == 2 else 'equal_hq' if hs == hc else 'impg_more_hq' if hs > hc else 'cosigt_more_hq')
    row['none_same'] = x['none_pair'] == x['cosigt_pair']
    row['shared_haps'] = len(set(x['sqrt_pair'].split(',')) & set(x['cosigt_pair'].split(',')))
    tru = set(x['true'].split(','))
    row['truth_haps_cosigt'], row['truth_haps_sqrt'] = len(set(x['cosigt_pair'].split(',')) & tru), len(set(x['sqrt_pair'].split(',')) & tru)
    row['sum_qv_sqrt_minus_cosigt'] = sum(map(float, x['sqrt_qv'].split(','))) - sum(map(float, x['cosigt_qv'].split(',')))
    res.append(row)
log(f'{len(res)} rows, {bad} rerun rank-1 mismatches with the stored calls')
cols = list(res[0].keys())
with open(out, 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in res: o.write('\t'.join(f'{r[c]:.6g}' if isinstance(r[c], float) else str(r[c]) for c in cols) + '\n')
for t in ('impgw', 'impgd'):
    for ns in (True, False):
        g = [r for r in res if r['tool'] == t and r['none_same'] == ns]
        log(f'{t}, none pair {"=" if ns else "!="} cosigt.fair: {len(g)} rows')
        for cat in ('both_hq', 'equal_hq', 'impg_more_hq', 'cosigt_more_hq'):
            h = [r for r in g if r['category'] == cat]
            if not h: continue
            gp = [r['sqrt-idf.rel_gap'] for r in h]; rk = [r['sqrt-idf.cosigt_rank'] for r in h]
            log(f'  {cat}: {len(h)}, cosigt pair tied with top under sqrt-idf {sum(r["sqrt-idf.rel_gap"] <= 1e-9 for r in h)}, '
                f'rank 2 {sum(x == 2 for x in rk)}, rank <= 5 {sum(x is not None and x <= 5 for x in rk)}, rel gap median {st.median(gp):.2e}, '
                f'< 1e-3 {sum(x < 1e-3 for x in gp)}, share 1 hap {sum(r["shared_haps"] == 1 for r in h)}, '
                f'sum QV sqrt-cosigt median {st.median(r["sum_qv_sqrt_minus_cosigt"] for r in h):.2f} (> 0 {sum(r["sum_qv_sqrt_minus_cosigt"] > 0 for r in h)}, < 0 {sum(r["sum_qv_sqrt_minus_cosigt"] < 0 for r in h)}), '
                f'more true haplotypes in the pair: cosigt {sum(r["truth_haps_cosigt"] > r["truth_haps_sqrt"] for r in h)}, sqrt-idf {sum(r["truth_haps_cosigt"] < r["truth_haps_sqrt"] for r in h)}')
