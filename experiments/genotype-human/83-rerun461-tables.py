#!/usr/bin/env python3
"""Tables of the impg #461 rerun (81-rerun461.sh, user 2026-12-20), next to the earlier runs.
Unit: one haplotype QV, high quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, NO_CALL = 2 QVs not high quality.
Sets: pilot (5 samples; same pair against cosigt.fair of the lambda01 fair run, fair.score.tsv) and holdout (10 samples; against
cosigt.fair of the holdout, holdout.score.tsv). Halves: even and odd positions of REGIONS.txt.
Writes OUT.accuracy.tsv (set x method), OUT.by_sample.tsv (set x method x sample) and OUT.time.tsv (tool x part from the steps tables:
index, per_region, per_sample_pilot, per_sample_holdout, pilot_total, holdout_total; syng.sqrt-idf = syng with its infer steps replaced
by the proto/syng-idf sqrt-idf infer steps).
Usage: 83-rerun461-tables.py TABLES_DIR REGIONS.txt SAMPLES.txt PILOT_SCORE.tsv HOLDOUT_SCORE.tsv STEPS_DIR,... OUT_PREFIX"""
import collections, csv, glob, sys, time
tdir, regf, sampf, pscore, hscore, steps, out = sys.argv[1:8]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 83-rerun461-tables: {m}', file=sys.stderr, flush=True)
half = {r.strip(): i % 2 for i, r in enumerate(open(regf))}
hold = open(sampf).read().split(); pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
keep = lambda r: not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta'
by = {}
def load(f, names, ss, tag=''):
    n = 0
    for r in csv.DictReader(open(f), delimiter='\t'):
        if not keep(r) or r['sample'] not in ss: continue
        if r['method'] == 'cosigt' and 'cosigt' in names:
            by[names['cosigt'], r['sample'], r['region']] = dict(r, QV_1=r['QV_1_published_cosigt'], QV_2=r['QV_2_published_cosigt']); n += 1
        elif r['method'] in names and r['method'] != 'cosigt': by[names[r['method']], r['sample'], r['region']] = r; n += 1
    log(f'{f}: {n} rows kept for {sorted(set(names.values()))}')
new = {'graph.r461.fastga': 'r461.impg.fastga', 'graph.r461.wfmash': 'r461.impg.wfmash', 'graph.r461.wfmash.k101': 'r461.impg.wfmash.k101',
       'graph.r461.det.fastga': 'r461.impg.fastga.det', 'graph.r461.det.wfmash': 'r461.impg.wfmash.det',
       'syng.r461': 'r461.syng', 'syng.r461.none': 'r461.syng.proto.none', 'syng.r461.sqrt-idf': 'r461.syng.proto.sqrt-idf'}
load(f'{tdir}/fair.score.tsv', {'cosigt': 'cosigt.published', 'cosigt.fair': 'cosigt.fair', 'graph.fair': 'fair.impg.fastga', 'graph.wfmash': 'fair.impg.wfmash',
     'graph.wfmash.k101': 'fair.impg.wfmash.k101', 'syng.fair': 'fair.syng'}, pilot)
load(f'{tdir}/holdout.score.tsv', {'cosigt': 'cosigt.published', 'cosigt.fair': 'cosigt.fair', 'graph.det': 'holdout.impg.fastga.det', 'graph.wfmash': 'holdout.impg.wfmash.det'}, hold)
load(f'{tdir}/holdout.score.tsv', {'cosigt.fair': 'cosigt.fair.tux'}, pilot)
load(f'{tdir}/idf.holdout.score.tsv', {'graph.idf.impgd.sqrt-idf': 'idf.impg.fastga.det.sqrt-idf', 'graph.idf.impgw.sqrt-idf': 'idf.impg.wfmash.det.sqrt-idf'}, hold)
load(pscore, new, pilot); load(hscore, {k: v for k, v in new.items() if k.startswith(('graph.r461.det', 'syng'))}, hold)   # graph.r461.* without det: pilot only
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: sorted([r['pred_1'], r['pred_2']]) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
acc, bys = [], []
for sname, ss in (('pilot', pilot), ('holdout', hold)):
    keys = sorted((s, g) for m, s, g in by if m == 'cosigt.fair' and s in ss)
    for m in sorted({m for m, s, g in by if s in ss}):
        x = [by[m, s, g] for s, g in keys]   # KeyError = a method without a row for a scored sample-region: stop
        h = [0, 0]
        for r in x: h[half[r['region']]] += nh(r)
        acc.append([sname, m, len(x), 2 * len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x), h[0], h[1],
                    sum(pair(r) is not None and pair(r) == pair(by['cosigt.fair', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x)])
        for s in ss: bys.append([sname, m, s, sum(nh(r) for r in x if r['sample'] == s), 2 * sum(r['sample'] == s for r in x)])
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('set\tmethod\tsample_regions\thaplotype_qvs\tno_call\thigh_qv\teven\todd\tsame_pair_cosigt.fair\tcalls_grch38\n')
    for a in acc: o.write('\t'.join(map(str, a)) + '\n')
with open(f'{out}.by_sample.tsv', 'w') as o:
    o.write('set\tmethod\tsample\thigh_qv\thaplotype_qvs\n')
    for a in bys: o.write('\t'.join(map(str, a)) + '\n')
st = collections.defaultdict(list)
for d in steps.split(','):
    run = 'pilot' if '/pilot/' in d + '/' else 'holdout'
    for f in sorted(glob.glob(f'{d}/*.tsv')):
        for l in open(f):
            tool, key, s, step, rc, wall, user, sys_, rss = l.rstrip('\n').split('\t')
            if rc != '0': log(f'non-zero step kept in the sums: {l.strip()}')
            tool = f'{run}.{tool}'
            part = ('index' if '_' not in key else 'per_region') if s == '-' else 'per_sample_holdout' if s in hold else 'per_sample_pilot' if s in pilot else None
            if part is None: raise SystemExit(f'unknown sample {s} in {f}')
            v = (float(wall), float(user) + float(sys_), int(rss) / 1024)
            if tool.startswith('holdout.syngidf.'): st[tool, part].append(v)
            else:
                st[tool, part].append(v)
                if tool == 'holdout.syng' and step != 'infer': st['holdout.syng.sqrt-idf', part].append(v)
for k in [k for k in st if k[0] == 'holdout.syngidf.sqrt-idf']: st['holdout.syng.sqrt-idf', k[1]] += st[k]
old = collections.defaultdict(dict)   # the 32933b8 holdout run (holdout.time.tsv): COSIGT and impg on the same tux layout
for r in csv.DictReader(open(f'{tdir}/holdout.time.tsv'), delimiter='\t'): old[r['tool']][r['part']] = r
with open(f'{out}.time.tsv', 'w') as o:
    o.write('tool\tpart\tsteps\twall_sum_h\tcpu_h\tmax_rss_mb\n')
    for t, p in sorted(old.items()):
        q = [p[k] for k in ('index', 'per_region', 'per_sample_pilot')]
        o.write(f'holdout32933b8.{t}\tpilot_total\t{sum(int(x["steps"]) for x in q)}\t{sum(float(x["wall_sum_h"]) for x in q):.3f}\t{sum(float(x["cpu_h"]) for x in q):.3f}\t{max(float(x["max_rss_mb"]) for x in q):.1f}\n')
        x = p['holdout_total']; o.write(f'holdout32933b8.{t}\tholdout_total\t{x["steps"]}\t{x["wall_sum_h"]}\t{x["cpu_h"]}\t{x["max_rss_mb"]}\n')
    for tool in sorted({k[0] for k in st}):
        for p in ('index', 'per_region', 'per_sample_pilot', 'per_sample_holdout', 'pilot_total', 'holdout_total'):
            w = 'per_sample_' + p.split('_')[0] if p.endswith('total') else None
            v = [x for k in st if k[0] == tool and (k[1] == p or (w and k[1] in ('index', 'per_region', w))) for x in st[k]]
            if p.endswith('total') and not st.get((tool, w)): continue
            if v: o.write(f'{tool}\t{p}\t{len(v)}\t{sum(x[0] for x in v) / 3600:.3f}\t{sum(x[1] for x in v) / 3600:.3f}\t{max(x[2] for x in v):.1f}\n')
for f in ('accuracy', 'time'): log(f'{out}.{f}.tsv:\n' + open(f'{out}.{f}.tsv').read())
