#!/usr/bin/env python3
"""Tables of the full CMRG run (91-full38.sh, draft H6, user 2026-12-21): 38 HPRCy1 samples at 30X, 326 CMRG regions.
Unit: one haplotype QV, high quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, NO_CALL = 2 QVs not high quality.
Sets: all (38 samples), pilot (5), holdout (10), new (the 23 not run before). Same pair = same unordered pair as COSIGT of this run.
Reproducibility: pairs of this run against r464 (89-rerun464.sh, same impg build and flags) on the 15 earlier samples.
Contention: per tool, the minutes of its run window (first start to last end in launch/TOOL.a|b.log) in the host's load monitor
(91-full38.sh launch: every 60 s, CPU% of processes outside the run), their outside core-hours, the minutes with more than 8 outside cores.
Usage: 92-full38-tables.py SCORE.tsv R464_PILOT_SCORE.tsv R464_HOLDOUT_SCORE.tsv HOST:STEPS_DIR,... OUT_PREFIX [LAUNCH_DIR,...]"""
import collections, csv, datetime, glob, os, re, sys, time
score, p464, h464, steps, out = sys.argv[1:6]; launch = sys.argv[6].split(',') if len(sys.argv) > 6 else []
def log(m): print(f'[{time.strftime("%FT%T%z")}] 92-full38-tables: {m}', file=sys.stderr, flush=True)
pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
hold = 'HG00741 HG01071 HG01106 HG01109 HG01175 HG01243 HG01258 HG01358 HG01361 HG01891'.split()
keep = lambda r: not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta'
names = {'cosigt': 'cosigt.published', 'cosigt.fair': 'cosigt', 'graph.r38.fastga': 'impg.fastga', 'graph.r38.wfmash': 'impg.wfmash', 'syng.r38': 'impg.syng'}
by = {}
for r in csv.DictReader(open(score), delimiter='\t'):
    if not keep(r) or r['method'] not in names: continue
    if r['method'] == 'cosigt': r = dict(r, QV_1=r['QV_1_published_cosigt'], QV_2=r['QV_2_published_cosigt'])
    by[names[r['method']], r['sample'], r['region']] = r
ss_all = sorted({s for m, s, g in by})
if len(ss_all) != 38: raise SystemExit(f'{len(ss_all)} samples in {score}, expected 38')
new = [s for s in ss_all if s not in pilot + hold]
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: sorted([r['pred_1'], r['pred_2']]) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
acc = []
for sname, ss in (('all', ss_all), ('pilot', pilot), ('holdout', hold), ('new', new)):
    keys = sorted((s, g) for m, s, g in by if m == 'cosigt' and s in ss)
    for m in ('cosigt.published', 'cosigt', 'impg.fastga', 'impg.wfmash', 'impg.syng'):
        x = [by[m, s, g] for s, g in keys]   # KeyError = a method without a row for a scored sample-region: stop
        acc.append([sname, m, len(ss), len(x), 2 * len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x),
                    sum(pair(r) is not None and pair(r) == pair(by['cosigt', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x)])
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('set\tmethod\tsamples\tsample_regions\thaplotype_qvs\tno_call\thigh_qv\tsame_pair_cosigt\tcalls_grch38\n')
    for a in acc: o.write('\t'.join(map(str, a)) + '\n')
# reproducibility against r464 on the 15 earlier samples (r464 pilot impg calls were Hogwild sort, so only its --deterministic rows)
old = {}
for f, ss, mm in ((p464, pilot, {'graph.r464.det.fastga': 'impg.fastga', 'graph.r464.det.wfmash': 'impg.wfmash'}),
                  (h464, hold, {'graph.r464.det.fastga': 'impg.fastga', 'graph.r464.det.wfmash': 'impg.wfmash', 'syng.r464': 'impg.syng'})):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if keep(r) and r['sample'] in ss and r['method'] in mm: old[mm[r['method']], r['sample'], r['region']] = r
with open(f'{out}.repro_r464.tsv', 'w') as o:
    o.write('method\tsamples\tsample_regions\tsame_pair_as_r464\thigh_qv_r38\thigh_qv_r464\n')
    for m in ('impg.fastga', 'impg.wfmash', 'impg.syng'):
        k = [x for x in old if x[0] == m and x in by]
        o.write(f'{m}\t{len({x[1] for x in k})}\t{len(k)}\t{sum(pair(by[x]) == pair(old[x]) for x in k)}\t{sum(nh(by[x]) for x in k)}\t{sum(nh(old[x]) for x in k)}\n')
st, hosts = collections.defaultdict(list), {}
for hd in steps.split(','):
    host, d = hd.split(':', 1)
    for f in sorted(glob.glob(f'{d}/*.tsv')):
        for l in open(f):
            tool, key, s, step, rc, wall, user, sys_, rss = l.rstrip('\n').split('\t')
            if rc != '0': log(f'non-zero step kept in the sums: {l.strip()}')
            if s != '-' and s not in ss_all: raise SystemExit(f'unknown sample {s} in {f}')
            hosts[tool] = host; part = ('index' if '_' not in key else 'per_region') if s == '-' else 'per_sample'
            st[tool, part].append((float(wall), float(user) + float(sys_), int(rss) / 1024))
with open(f'{out}.time.tsv', 'w') as o:
    o.write('tool\thost\tpart\tsteps\twall_sum_h\tcpu_h\tmax_rss_mb\n')
    for tool in sorted({k[0] for k in st}):
        for p in ('index', 'per_region', 'per_sample', 'total'):
            v = [x for k in st if k[0] == tool and (p == 'total' or k[1] == p) for x in st[k]]
            if v: o.write(f'{tool}\t{hosts[tool]}\t{p}\t{len(v)}\t{sum(x[0] for x in v) / 3600:.3f}\t{sum(x[1] for x in v) / 3600:.3f}\t{max(x[2] for x in v):.1f}\n')
if launch:
    with open(f'{out}.contention.tsv', 'w') as o:
        o.write('tool\thost\tstart\tend\tminutes_monitored\toutside_core_h\tminutes_outside_gt8_cores\tmax_outside_cores\n')
        for d in launch:
            host = os.path.basename(os.path.dirname(d.rstrip('/'))); win = collections.defaultdict(list)
            for f in glob.glob(f'{d}/*.log'):
                t = os.path.basename(f).rsplit('.', 2)[0]
                for l in open(f):
                    m = re.match(r'\[([^]]+)\] (start holdout graph|end holdout sample)', l)
                    if m: win[t].append(datetime.datetime.fromisoformat(m.group(1)))
            rows = [(datetime.datetime.fromisoformat(a), float(c)) for a, _, c in (l.rstrip('\n').split('\t') for l in open(glob.glob(f'{d}/load.*.tsv')[0]))]
            for t, ts in sorted(win.items()):
                a, b = min(ts), max(ts); x = [c for w, c in rows if a <= w <= b]
                o.write(f'{t}\t{host}\t{a.isoformat()}\t{b.isoformat()}\t{len(x)}\t{sum(x) / 100 / 60:.2f}\t{sum(c > 800 for c in x)}\t{max(x) / 100:.1f}\n')
    log(f'{out}.contention.tsv:\n' + open(f'{out}.contention.tsv').read())
for f in ('accuracy', 'repro_r464', 'time'): log(f'{out}.{f}.tsv:\n' + open(f'{out}.{f}.tsv').read())
