#!/usr/bin/env python3
"""Tables of the SIFT IDF node weight (75-idf-run.sh, scored by 76-idf-score.sh). Baselines from the holdout score table (57-holdout-tables.py):
cosigt.published, cosigt.fair, graph.det (impg FastGA default) and graph.wfmash, on the same graphs.
Unit: one haplotype QV, high quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, NO_CALL = 2 QVs not high quality.
Writes OUT.accuracy.tsv (set x method: QVs > 33, halves, same pair as cosigt.fair, GRCh38 calls, sample-regions with more / fewer QVs > 33
than the same aligner's holdout call), OUT.regions.tsv (set x method x region: QVs > 33 of the method and of its baseline, only regions
that differ) and OUT.time.tsv (tool x step: steps, wall-sum h, CPU h, max peak RSS MB).
Usage: 77-idf-tables.py HOLDOUT_SCORE.tsv REGIONS.txt SET=IDF_SCORE.tsv[,SET=...] STEPS.tsv OUT_PREFIX"""
import collections, csv, sys, time
hscore, regf, idfs, steps, out = sys.argv[1:6]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 77-idf-tables: {m}', file=sys.stderr, flush=True)
half = {r.strip(): i % 2 for i, r in enumerate(open(regf))}
pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
V = ('none', 'idf', 'sqrt-idf', 'idf.nomask')
base = {'cosigt.fair': 'cosigt.fair', 'graph.det': 'impg.fastga', 'graph.wfmash': 'impg.wfmash'}
name = dict(base, **{f'graph.idf.{t}.{v}': f'impg.{a}.{v}' for t, a in (('impgd', 'fastga'), ('impgw', 'wfmash')) for v in V})
ref = {n: ('impg.fastga' if '.fastga' in n else 'impg.wfmash') for n in name.values() if n.startswith('impg.')}
keep = lambda r: not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta'
by, sets = {}, {}
for r in csv.DictReader(open(hscore), delimiter='\t'):
    if keep(r) and r['method'] in base: by[name[r['method']], r['sample'], r['region']] = r
    if keep(r) and r['method'] == 'cosigt':
        by['cosigt.published', r['sample'], r['region']] = dict(r, QV_1=r['QV_1_published_cosigt'], QV_2=r['QV_2_published_cosigt'])
for x in idfs.split(','):
    s, f = x.split('=')
    n = 0
    for r in csv.DictReader(open(f), delimiter='\t'):
        if keep(r) and r['method'] in name and r['method'] not in base: by[name[r['method']], r['sample'], r['region']] = r; n += 1; sets.setdefault(s, set()).add(r['sample'])
    log(f'{f}: {n} rows of the IDF methods, set {s}, samples {sorted(sets[s])}')
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: sorted([r['pred_1'], r['pred_2']]) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
methods = ['cosigt.published', 'cosigt.fair'] + [n for n in name.values() if n.startswith('impg.')]
acc, reg = [], []
for sname, ss in sets.items():
    keys = sorted((s, g) for m, s, g in by if m == 'cosigt.fair' and s in ss)
    for m in methods:
        x = [by[m, s, g] for s, g in keys]   # KeyError = a method without a row for a scored sample-region: stop
        h = [0, 0]
        for r in x: h[half[r['region']]] += nh(r)
        d = [nh(r) - nh(by[ref[m], r['sample'], r['region']]) for r in x] if m in ref else []
        acc.append([sname, m, len(x), 2 * len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x), h[0], h[1],
                    sum(pair(r) is not None and pair(r) == pair(by['cosigt.fair', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x),
                    sum(v > 0 for v in d), sum(v < 0 for v in d), sum(d)])
        if m in ref and m != ref[m]:
            pr = collections.defaultdict(lambda: [0, 0, ''])
            for r in x: p = pr[r['region']]; p[0] += nh(r); p[1] += nh(by[ref[m], r['sample'], r['region']]); p[2] = r['gene']
            reg += [[sname, m, g, p[2], p[0], p[1], p[0] - p[1]] for g, p in sorted(pr.items()) if p[0] != p[1]]
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('set\tmethod\tsample_regions\thaplotype_qvs\tno_call\thigh_qv\teven\todd\tsame_pair_cosigt.fair\tcalls_grch38\tvs_baseline_more\tvs_baseline_fewer\tvs_baseline_net\n')
    for a in acc: o.write('\t'.join(map(str, a)) + '\n')
with open(f'{out}.regions.tsv', 'w') as o:
    o.write('set\tmethod\tregion\tgene\thigh_qv\thigh_qv_baseline\tdelta\n')
    for a in reg: o.write('\t'.join(map(str, a)) + '\n')
st = collections.defaultdict(list)
for l in open(steps):
    tool, key, s, step, rc, wall, user, sys_, rss = l.rstrip('\n').split('\t')
    if rc != '0': log(f'non-zero step kept in the sums: {l.strip()}')
    st[tool, 'bwa' if step.startswith('bwa.') else step].append((float(wall), float(user) + float(sys_), int(rss) / 1024))
with open(f'{out}.time.tsv', 'w') as o:
    o.write('tool\tstep\tsteps\twall_sum_h\tcpu_h\tmax_rss_mb\n')
    for k in sorted(st):
        v = st[k]; o.write(f'{k[0]}\t{k[1]}\t{len(v)}\t{sum(x[0] for x in v) / 3600:.4f}\t{sum(x[1] for x in v) / 3600:.4f}\t{max(x[2] for x in v):.1f}\n')
for f in ('accuracy', 'time'): log(f'{out}.{f}.tsv:\n' + open(f'{out}.{f}.tsv').read())
