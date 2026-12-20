#!/usr/bin/env python3
"""Why the SYNG path loses haplotypes against the graph path (81-rerun461.sh, user 2026-12-20).
Failures: sample-regions where syng.r461 has fewer QVs > 33 than the impg FastGA graph path of the same set (pilot: graph.r461.fastga,
holdout: graph.r461.det.fastga). Both read the same recruited reads, so read recruitment is shared and not a category.
For each failure we rerun genotype-infer (proto/syng-idf, --node-weight none = the 50e977a call) on the region alone with --top-n 100000
(every pair ranked) and classify: no_call (no PASS call), candidate (a truth haplotype is not among the SYNG candidate intervals),
scoring (both truths are candidates, the true pair ranks below the call). Rank 1 of every rerun is checked against the stored call.
Also: the QVs > 33 of syng.r461.sqrt-idf (proto/syng-idf) in each failure.
Writes OUT.tsv (one row per failure) and prints the counts per set and category.
Usage: 84-syng-failures.py SCORE.tsv[,SCORE.tsv] SYNG_DIR IMPG_WRAPPER PART_DIR GRAPHREF_DIR WORK_DIR OUT.tsv THREADS"""
import collections, csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
scores, sd, impg, part, gref, work, out, threads = sys.argv[1:9]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 84-syng-failures: {m}', file=sys.stderr, flush=True)
pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
by = {}
for f in scores.split(','):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['method'] in ('syng.r461', 'syng.r461.sqrt-idf', 'graph.r461.fastga', 'graph.r461.det.fastga') and not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta':
            by[r['method'], r['sample'], r['region']] = r
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
fails = []
for (m, s, g), r in sorted(by.items()):
    if m != 'syng.r461': continue
    ref = by[('graph.r461.fastga' if s in pilot else 'graph.r461.det.fastga'), s, g]
    if nh(r) < nh(ref): fails.append((s, g, r, ref))
log(f'{len(fails)} failures (syng fewer QVs > 33 than the FastGA graph path)')
def iv(x):   # CONTIG:START-END[(S)] -> (contig, start, end)
    x = x.split('(')[0]; c, ab = x.rsplit(':', 1); a, b = ab.split('-'); return c, int(a), int(b)
def one(f):
    s, g, r, ref = f; c, st, en = g.split('_'); d = f'{work}/{s}.{g}'; os.makedirs(d, exist_ok=True)
    open(f'{d}/t.bed', 'w').write(f'grch38#1#{c}\t{st}\t{en}\t{g}\n')
    cmd = [impg, 'genotype-infer', '-a', f'{sd}/{c}/panel', '-p', f'{sd}/{c}/{s}.pack', '--target-bed', f'{d}/t.bed', '--ploidy', '2', '--stitch', 'none',
           '--top-n', '100000', '--sequence-files', f'{part}/{c}.fa.gz', f'{gref}/{c}.grch38.fa.gz', '--node-weight', 'none', '-t', '1', '-O', f'{d}/all.tsv']
    if os.path.exists(f'{sd}/{c}/{s}.gaf'): cmd[6:6] = ['--gaf', f'{sd}/{c}/{s}.gaf']
    with open(f'{d}/log', 'w') as lg: subprocess.run(cmd, check=True, stdout=lg, stderr=lg)
    hdr, rows = None, []
    for l in open(f'{d}/all.tsv'):
        x = l.rstrip('\n').split('\t')
        if x[0] == '#rank': hdr = ['rank'] + x[1:]; continue
        if not l.startswith('#'): rows.append(dict(zip(hdr, x)))
    truth = [iv(r['true_1']), iv(r['true_2'])]
    cands = {iv(v) for y in rows if y['regions'] not in ('', '.', 'NA') for v in y['regions'].split(',')}
    hit = lambda t, v: t[0] == v[0] and min(t[2], v[2]) > max(t[1], v[1])
    tin = [any(hit(t, v) for v in cands) for t in truth]
    rank, gap = 'NA', 'NA'
    for y in rows:
        if y['regions'] in ('', '.', 'NA'): continue
        p = [iv(v) for v in y['regions'].split(',')]
        if (hit(truth[0], p[0]) and hit(truth[1], p[1])) or (hit(truth[0], p[1]) and hit(truth[1], p[0])):
            rank = y['rank']; gap = f"{float(rows[0]['similarity']) - float(y['similarity']):.6f}"; break
    stored = r['pred_1'], r['pred_2']
    top = rows[0]['regions'] if rows else 'NA'
    t1 = [iv(v) for v in top.split(',')] if rows and top not in ('', '.', 'NA') else []
    same = r['status'] == 'ok' and len(t1) == 2 and ((hit(iv(stored[0]), t1[0]) and hit(iv(stored[1]), t1[1])) or (hit(iv(stored[0]), t1[1]) and hit(iv(stored[1]), t1[0])))
    cat = 'no_call' if r['status'] != 'ok' or not rows or rows[0].get('status') != 'PASS' else 'candidate' if not all(tin) else 'scoring'
    return [('pilot' if s in pilot else 'holdout'), s, g, r['gene'], cat, nh(r), nh(ref), sum(tin), len(cands), rank, gap, r['QV_1'], r['QV_2'], ref['QV_1'], ref['QV_2'],
            ','.join(stored), r['true_1'] + ',' + r['true_2'], top, int(same), nh(by['syng.r461.sqrt-idf', s, g])]
with ThreadPoolExecutor(int(threads)) as ex: res = list(ex.map(one, fails))
with open(out, 'w') as o:
    o.write('set\tsample\tregion\tgene\tcategory\tsyng_high_qv\tgraph_high_qv\ttruths_in_candidates\tcandidates\ttrue_pair_rank\ttrue_pair_cos_gap\tsyng_QV_1\tsyng_QV_2\tgraph_QV_1\tgraph_QV_2\tsyng_call\ttruth\trerun_rank1\trank1_is_call\tsyng_sqrt_idf_high_qv\n')
    for x in res: o.write('\t'.join(map(str, x)) + '\n')
log(f'rank 1 of the rerun = stored call: {sum(x[-2] for x in res)} of {len(res)}')
n = collections.Counter((x[0], x[4]) for x in res); log('counts (set, category): ' + ', '.join(f'{k[0]} {k[1]} {v}' for k, v in sorted(n.items())))
f = collections.Counter((x[0], x[4]) for x in res if x[-1] >= x[6]); log('of these, sqrt-idf reaches the graph count (set, category): ' + ', '.join(f'{k[0]} {k[1]} {v}' for k, v in sorted(f.items())))
