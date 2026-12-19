#!/usr/bin/env python3
"""Tables of the FastGA-filter holdout (54-holdout-run.sh, scored by 56-holdout-score.sh with 07-score.py FAIR=1).
Sets: holdout (the 10 samples of samples.txt) and pilot (the 5 pilot samples, rerun with the same build and --deterministic).
Unit: one haplotype QV, high quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, NO_CALL = 2 QVs not high quality.
Halves: even and odd positions of the sorted region list (cosigt-mode/regions.txt), as 33-fair-tables.py.
Writes OUT.accuracy.tsv (set x method: QVs > 33, halves, same pair as cosigt.fair, calls with a GRCh38 haplotype, sample-regions with
more / fewer QVs > 33 than impg.fastga and the net), OUT.by_sample.tsv (set x method x sample: QVs > 33) and OUT.time.tsv (tool x part:
steps, wall-sum h, CPU h, max peak RSS MB; parts index, per_region, per_sample of each set, and holdout_total = index + per_region +
per_sample of the holdout samples).
Usage: 57-holdout-tables.py SCORE.tsv REGIONS.txt SAMPLES.txt STEPS_DIR OUT_PREFIX"""
import collections, csv, glob, sys, time
score, regf, sampf, steps, out = sys.argv[1:6]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 57-holdout-tables: {m}', file=sys.stderr, flush=True)
half = {r.strip(): i % 2 for i, r in enumerate(open(regf))}
hold = open(sampf).read().split(); pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
name = {'cosigt_published': 'cosigt.published', 'cosigt': 'cosigt.published.rescored', 'cosigt.fair': 'cosigt.fair', 'graph.det': 'impg.fastga',
        'graph.fastga.mml1k': 'impg.fastga.mml1k', 'graph.fastga.mml1k.k101': 'impg.fastga.mml1k.k101', 'graph.wfmash': 'impg.wfmash'}
rows = [r for r in csv.DictReader(open(score), delimiter='\t') if not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta']
by = {}
for r in rows:
    if r['method'] in name: by[r['method'], r['sample'], r['region']] = r
    if r['method'] == 'cosigt':   # published QVs of the published calls
        by['cosigt_published', r['sample'], r['region']] = dict(r, QV_1=r['QV_1_published_cosigt'], QV_2=r['QV_2_published_cosigt'])
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: sorted([r['pred_1'], r['pred_2']]) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
log(f'{len(rows)} scored rows, {len(by)} rows of the {len(name)} methods, holdout {hold}')
acc, bys = [], []
for sname, ss in (('holdout', hold), ('pilot', pilot)):
    keys = sorted((s, g) for m, s, g in by if m == 'cosigt.fair' and s in ss)
    if len(keys) != len({(s, g) for m, s, g in by if s in ss}): raise SystemExit(f'{sname}: cosigt.fair lacks sample-regions that other methods have')
    for m in name:
        x = [by[m, s, g] for s, g in keys]   # KeyError = a method without a row for a scored sample-region: stop
        h = [0, 0]
        for r in x: h[half[r['region']]] += nh(r)
        d = [nh(r) - nh(by['graph.det', r['sample'], r['region']]) for r in x]
        acc.append([sname, name[m], len(x), 2 * len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x), h[0], h[1],
                    sum(pair(r) is not None and pair(r) == pair(by['cosigt.fair', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x),
                    sum(v > 0 for v in d), sum(v < 0 for v in d), sum(d)])
        for s in ss: bys.append([sname, name[m], s, sum(nh(r) for r in x if r['sample'] == s), 2 * sum(r['sample'] == s for r in x)])
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('set\tmethod\tsample_regions\thaplotype_qvs\tno_call\thigh_qv\teven\todd\tsame_pair_cosigt.fair\tcalls_grch38\tvs_impg.fastga_more\tvs_impg.fastga_fewer\tvs_impg.fastga_net\n')
    for a in acc: o.write('\t'.join(map(str, a)) + '\n')
with open(f'{out}.by_sample.tsv', 'w') as o:
    o.write('set\tmethod\tsample\thigh_qv\thaplotype_qvs\n')
    for a in bys: o.write('\t'.join(map(str, a)) + '\n')
st = collections.defaultdict(list); host = {}
for f in glob.glob(f'{steps}/*.tsv'):
    for l in open(f):
        tool, key, s, step, rc, wall, user, sys_, rss = l.rstrip('\n').split('\t')
        if rc != '0': log(f'non-zero step kept in the sums: {l.strip()}')
        part = 'index' if '_' not in key else 'per_region' if s == '-' else 'per_sample_holdout' if s in hold else 'per_sample_pilot' if s in pilot else None
        if part is None: raise SystemExit(f'unknown sample {s} in {f}')
        st[tool, part].append((float(wall), float(user) + float(sys_), int(rss) / 1024))
for h in glob.glob(f'{steps}/../logs/*.graph.24-39_72-87.log'):
    for l in open(h):
        if 'start holdout graph' in l: t = l.split('start holdout graph ')[1].split(' on ')[0]; host[t] = l.split(' on ')[1].split(':')[0]; break
with open(f'{out}.time.tsv', 'w') as o:
    o.write('tool\thost\tpart\tsteps\twall_sum_h\tcpu_h\tmax_rss_mb\n')
    for tool in sorted({k[0] for k in st}):
        for p in ('index', 'per_region', 'per_sample_holdout', 'per_sample_pilot', 'holdout_total'):
            v = [x for k in st if k[0] == tool and (k[1] == p or (p == 'holdout_total' and k[1] in ('index', 'per_region', 'per_sample_holdout'))) for x in st[k]]
            if v: o.write(f'{tool}\t{host.get(tool, "NA")}\t{p}\t{len(v)}\t{sum(x[0] for x in v) / 3600:.3f}\t{sum(x[1] for x in v) / 3600:.3f}\t{max(x[2] for x in v):.1f}\n')
for f in ('accuracy', 'by_sample', 'time'): log(f'{out}.{f}.tsv:\n' + open(f'{out}.{f}.tsv').read())
