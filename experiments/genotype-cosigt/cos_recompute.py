#!/usr/bin/env python3
"""Recompute impg's diploid cosine call per window from `impg genotype cos --emit-report` dumps, with and without two filters.
Usage: cos_recompute.py WINDOWS.tsv REPORT_DIR OUT_PREFIX
WINDOWS.tsv: partition, chrom, start, end (the windows of one sample's impg mosaic); the report of each window is
REPORT_DIR/<chrom>_<start>_<end>.tsv. Modes:
  raw  every candidate and node, as impg does (must reproduce impg's top pair);
  rep  nodes whose sample count is above Q3 + 1.5 IQR of the nonzero sample counts over the window's nodes are masked
       (repeats whose reads come from the whole genome, cf. the COSIGT outlier-node filter);
  anc  candidates with fewer than half the anchors of the window's best-anchored candidate are dropped (paralog hits);
  rep_anc both.
Writes OUT_PREFIX.<mode>.mosaic.tsv (phase, partition, chrom, start, end, path, path_start, path_end) and OUT_PREFIX.calls.tsv."""
import collections, itertools, math, statistics, sys, time
win_tsv, rdir, out = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%F %T %Z')}] cos_recompute: {m}", file=sys.stderr, flush=True)
MODES = ('raw', 'rep', 'anc', 'rep_anc')
def sections(path):
    sec, cur = {}, None
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('#section\t'): cur = l.split('\t')[1]; sec[cur] = []; continue
        if cur and not l.startswith('#'): sec[cur].append(l.split('\t'))
    return sec
mos = {m: open(f'{out}.{m}.mosaic.tsv', 'w') for m in MODES}
calls = open(f'{out}.calls.tsv', 'w')
calls.write('partition\twindow\tmode\tcandidates_kept\tnodes_masked\tcosine\thap1\thap2\timpg_top\n')
n_win, n_nocall, agree = 0, 0, 0
for l in open(win_tsv):
    part, c, s, e = l.rstrip('\n').split('\t'); w = f'{c}:{s}-{e}'; n_win += 1
    try: sec = sections(f'{rdir}/{c}_{s}_{e}.tsv')
    except FileNotFoundError:
        if 'zero coverage' not in open(f'{rdir}/{c}_{s}_{e}.log').read(): raise SystemExit(f'missing report for {w}')
        n_nocall += 1; log(f'{w}: no report, impg NO_CALL (zero coverage)'); continue
    cand = {}
    for f in sec['candidates'][1:]:
        cand[int(f[0])] = dict(path=f[1], start=int(f[3]), end=int(f[4]), anchors=int(f[6]), feat={})
    for f in sec['candidate_features'][1:]:
        cand[int(f[0])]['feat'][int(f[2])] = int(f[4])
    sc = {int(f[0]): int(f[1]) for f in sec['sample_locus_features'][1:]}
    top = sec['result_scores'][1]; impg_top = top[9] if len(top) > 9 else '.'
    nz = sorted(v for v in sc.values() if v > 0)
    q1, q3 = (statistics.quantiles(nz, n=4)[0], statistics.quantiles(nz, n=4)[2]) if len(nz) >= 4 else (0, math.inf)
    hi = q3 + 1.5 * (q3 - q1)
    amax = max(x['anchors'] for x in cand.values())
    for m in MODES:
        keep = [i for i, x in cand.items() if 'anc' not in m or x['anchors'] >= amax / 2]
        masked = {n for n, v in sc.items() if v > hi} if 'rep' in m else set()
        uni = set().union(*(cand[i]['feat'] for i in keep)) - masked
        snorm = math.sqrt(sum(sc.get(n, 0) ** 2 for n in uni))
        best = (-1, None)
        for a, b in itertools.combinations_with_replacement(sorted(keep), 2):
            g = collections.Counter({n: v for n, v in cand[a]['feat'].items() if n not in masked})
            g.update({n: v for n, v in cand[b]['feat'].items() if n not in masked})
            gn = math.sqrt(sum(v * v for v in g.values()))
            cs = sum(sc.get(n, 0) * v for n, v in g.items()) / (snorm * gn) if snorm and gn else 0.0
            if cs > best[0] + 1e-12: best = (cs, (a, b))
        if best[1] is None: log(f'{w} {m}: no pair'); continue
        a, b = best[1]
        for ph, i in ((0, a), (1, b)):
            mos[m].write(f"{ph}\t{part}\t{c}\t{s}\t{e}\t{cand[i]['path']}\t{cand[i]['start']}\t{cand[i]['end']}\n")
        pair = f"{cand[a]['path']},{cand[b]['path']}"
        if m == 'raw' and sorted(pair.split(',')) == sorted(impg_top.split(',')): agree += 1
        calls.write(f'{part}\t{w}\t{m}\t{len(keep)}/{len(cand)}\t{len(masked)}\t{best[0]:.6f}\t{cand[a]["path"]}\t{cand[b]["path"]}\t{impg_top}\n')
log(f'{n_win} windows, {n_nocall} without candidates, raw top pair equal to impg genotype cos top pair in {agree}')
