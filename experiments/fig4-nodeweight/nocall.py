#!/usr/bin/env python3
"""NO_CALL rows that the sqrt-idf weight adds on the yeast12 Fig. 4 runs, and what the candidates of those windows look like.
Usage: nocall.py W OUT_PREFIX   (W = analysis/yeast12/genotype-22ea631, with none/, sqrt-idf/ and variants/0 of variants.sh)
A window is weight-caused when sqrt-idf writes NO_CALL "zero coverage over candidate graph features" and none calls it.
Per window: H candidates, nodes, nodes on every candidate (weight 0), of them with different copy numbers, candidate pairs with
equal node-count bags, of them with equal walks (same syncmers in the same order, up to reversal) and different edges
(from the copy/order diagnostics line of the prototype, variant 0 = sqrt-idf), the none call and its score status (score12nd: truth of the draft Fig. 4).
Writes OUT_PREFIX.windows.tsv (one row per sample and window) and OUT_PREFIX.summary.tsv (one row per sample)."""
import collections, re, sys, time
W, out = sys.argv[1:3]
SAMPLES = 'sim.2 sim.5 sim.10 sim.30 sra.AIS'.split()
def log(m): print(f"[{time.strftime('%F %T %Z')}] nocall: {m}", file=sys.stderr, flush=True)
def calls(path):
    d = {}
    for l in open(path):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t'); d[f'{f[2]}:{f[3]}-{f[4]}'] = f
    return d
WREG = re.compile(r'\] (\S+): syncmer node weight \S+ over (\d+) candidates, (\d+) nodes, (\d+) on every candidate')
DREG = re.compile(r'\] (\S+): copy/order diagnostics: (\d+) candidates, (\d+) nodes, (\d+) on every candidate, (\d+) of them with different copy numbers; (\d+) candidate pairs, (\d+) with equal node-count bags: (\d+) equal walks, (\d+) different walks, (\d+) of them with different edges')
rows, summ = [], []
for s in SAMPLES:
    none, idf = calls(f'{W}/none/{s}.calls.tsv'), calls(f'{W}/sqrt-idf/{s}.calls.tsv')
    wt = {m.group(1): m.groups()[1:] for m in map(WREG.search, open(f'{W}/sqrt-idf/{s}.infer.log')) if m}
    dg = {m.group(1): m.groups()[1:] for m in map(DREG.search, open(f'{W}/variants/0/{s}.infer.log')) if m}
    st = {f[2]: f[4] for f in (l.rstrip('\n').split('\t') for l in open(f'{W}/none/score12nd/windows.tsv')) if f[0] == s}
    if set(none) != set(idf): sys.exit(f'{s}: none and sqrt-idf call different windows')
    n_idf_nc = sum(f[-1].startswith('NO_CALL') for f in idf.values())
    weight = [w for w, f in idf.items() if f[-1] == 'NO_CALL:sample pack has zero coverage over candidate graph features' and not none[w][-1].startswith('NO_CALL')]
    for w in weight:
        h, nodes, zero = map(int, wt[w])
        d = list(map(int, dg[w]))
        if d[0] != h: sys.exit(f'{s} {w}: {h} candidates in the weight line, {d[0]} in the diagnostics')
        rows.append([s, w, h, nodes, zero, 'all_weights_zero' if zero == nodes else 'no_reads_on_weighted_nodes', d[3], d[4], d[5], d[6], d[7], d[8], none[w][9], none[w][-1], st.get(w, 'no_equal_window_row')])
    k = [r for r in rows if r[0] == s]
    summ.append([s, len(idf), n_idf_nc, sum(f[-1].startswith('NO_CALL') for f in none.values()), len(k), sum(r[2] == 1 for r in k),
                 sum(r[5] == 'all_weights_zero' for r in k), sum(r[2] > 1 for r in k), sum(r[2] > 1 and r[5] == 'all_weights_zero' and r[8] == r[7] and r[9] == r[7] for r in k), sum(r[6] > 0 for r in k), sum(r[11] > 0 for r in k)])
    log(f'{s}: {len(k)} weight-caused NO_CALL of {n_idf_nc} sqrt-idf NO_CALL; H = 1 in {summ[-1][5]}, all weights zero in {summ[-1][6]}, H > 1 in {summ[-1][7]}, H > 1 with all weights zero and all candidates the same walk in {summ[-1][8]}')
with open(f'{out}.windows.tsv', 'w') as o:
    o.write('sample\twindow\tcandidates\tnodes\tnodes_weight_zero\tcause\tnodes_on_all_diff_copies\tcandidate_pairs\tpairs_equal_bags\tpairs_equal_walks\tpairs_diff_walks\tpairs_diff_edges\tnone_call\tnone_filter\tnone_score_status\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
with open(f'{out}.summary.tsv', 'w') as o:
    o.write('sample\twindows\tsqrt_idf_no_call\tnone_no_call\tweight_no_call\tweight_no_call_one_candidate\tweight_no_call_all_weights_zero\tweight_no_call_several_candidates\tseveral_all_weights_zero_all_equal_walks\twith_nodes_diff_copies\twith_pairs_diff_edges\n')
    for r in summ: o.write('\t'.join(map(str, r)) + '\n')
log(f'wrote {out}.windows.tsv ({len(rows)} rows) and {out}.summary.tsv')
