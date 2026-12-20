#!/usr/bin/env python3
"""Tables of the four cosine variants (85-cnvar.sh, user 2026-12-20): 0 = sqrt-idf (main 22ea631), a = sqrt-idf-copy, b = 0 + edge
features, ab = a + b; graph path with FastGA (graph.cn.*) and wfmash (graph.cnw.*) region graphs of r461, and SYNG (syng.cn.*).
Unit: one haplotype QV, high quality = QV > 33, sample-regions with exactly 2 truth haplotypes (as 83-rerun461-tables.py).
Same pair: against cosigt.fair (pilot: fair.score.tsv, lambda01 fair run; holdout: holdout.score.tsv). Changes: sample-regions whose
called pair differs from variant 0 of the same input, and the high-quality QVs gained and lost there.
Time: the r461 total of the input (r461.time.tsv: pilot_total, holdout_total) minus its genotype step (graph: cos, SYNG: infer, from the
r461 steps) plus the variant's genotype step (85-cnvar.sh steps). Peak RSS: maximum of the r461 total and the variant's step.
Usage: 87-cnvar-tables.py TABLES_DIR CNVAR_SCORE_DIR R461_STEPS_DIR CNVAR_STEPS_DIR OUT_PREFIX
  R461_STEPS_DIR: pilot.impgd/ pilot.impgw/ holdout.impgd/ holdout.impgw/ (54-holdout-run.sh step tables) and syngidf/ (81-rerun461.sh)
  CNVAR_STEPS_DIR: graph.pilot/ graph.pilot.impgw/ graph.holdout/ graph.holdout.impgw/ syng/ (85-cnvar.sh step tables)"""
import collections, csv, glob, sys, time
tdir, sdir, r461, cnd, out = sys.argv[1:6]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 87-cnvar-tables: {m}', file=sys.stderr, flush=True)
pilot = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
keep = lambda r: not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta'
by = {}
for f, ss_name in ((f'{tdir}/fair.score.tsv', 'pilot'), (f'{tdir}/holdout.score.tsv', 'holdout')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['method'] == 'cosigt.fair' and keep(r) and (r['sample'] in pilot) == (ss_name == 'pilot'): by[ss_name, 'cosigt.fair', r['sample'], r['region']] = r
for sname in ('pilot', 'holdout'):
    n = 0
    for r in csv.DictReader(open(f'{sdir}/cnvar.{sname}.score.tsv'), delimiter='\t'):
        if keep(r) and r['method'].startswith(('graph.cn', 'syng.cn')): by[sname, r['method'], r['sample'], r['region']] = r; n += 1
    log(f'{sname}: {n} scored rows of the variants')
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: tuple(sorted([r['pred_1'], r['pred_2']])) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
acc = []
for sname in ('pilot', 'holdout'):
    keys = sorted((s, g) for st, m, s, g in by if st == sname and m == 'cosigt.fair')
    for m in sorted({m for st, m, s, g in by if st == sname}):
        x = [by[sname, m, s, g] for s, g in keys]   # KeyError = a method without a row for a scored sample-region: stop
        base = m.rsplit('.', 1)[0] + '.0' if m != 'cosigt.fair' else m
        ch = [(r, by[sname, base, r['sample'], r['region']]) for r in x if m != base and pair(r) != pair(by[sname, base, r['sample'], r['region']])]
        acc.append([sname, m, len(x), 2 * len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x),
                    sum(pair(r) is not None and pair(r) == pair(by[sname, 'cosigt.fair', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x),
                    len(ch), sum(max(nh(r) - nh(b), 0) for r, b in ch), sum(max(nh(b) - nh(r), 0) for r, b in ch)])
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('set\tmethod\tsample_regions\thaplotype_qvs\tno_call\thigh_qv\tsame_pair_cosigt.fair\tcalls_grch38\tpairs_changed_vs_0\thigh_qv_gained\thigh_qv_lost\n')
    for a in acc: o.write('\t'.join(map(str, a)) + '\n')
log(f'wrote {out}.accuracy.tsv ({len(acc)} rows)')
# time
tot = {(r['tool'], r['part']): r for r in csv.DictReader(open(f'{tdir}/r461.time.tsv'), delimiter='\t')}
def steps(pattern, want):
    w = c = 0.0; m = 0; n = 0
    for f in glob.glob(pattern):
        for l in open(f):
            v = l.rstrip('\n').split('\t')
            if not want(v): continue
            if v[-5] != '0': sys.exit(f'{f}: step exited {v[-5]}: {l.strip()}')
            w += float(v[-4]); c += float(v[-3]) + float(v[-2]); m = max(m, int(v[-1])); n += 1
    if n == 0: sys.exit(f'no step rows for {pattern}')
    return n, w / 3600, c / 3600, m / 1024
rows = []
for sname in ('pilot', 'holdout'):
    for inp, tool, odir in (('cn', 'impgd', f'graph.{sname}'), ('cnw', 'impgw', f'graph.{sname}.impgw'), ('syng', 'syng', 'syng')):
        tk = (f'{sname}.{tool}' if tool != 'syng' else 'holdout.syng.sqrt-idf', f'{sname}_total')
        t = tot[tk]
        if tool == 'syng':
            ss = set(pilot) if sname == 'pilot' else None
            sel = lambda v, ss=ss: v[3] == 'infer' and ((v[2] in ss) if ss else (v[2] not in pilot))
            old = steps(f'{r461}/syngidf/*.tsv', lambda v, sel=sel: v[0] == 'syngidf.sqrt-idf' and sel(v))
        else:
            old = steps(f'{r461}/{sname}.{tool}/{tool}.*.sample.tsv', lambda v: v[3] == 'cos' and ((v[2] in pilot) == (sname == 'pilot')))
        for n in ('0', 'a', 'b', 'ab'):
            if tool == 'syng': new = steps(f'{cnd}/{odir}/steps/*.tsv', lambda v, n=n, sel=sel: v[0] == f'cnvar.{n}' and sel(v))
            else: new = steps(f'{cnd}/{odir}/steps/*.tsv', lambda v, n=n: v[2] == f'cos.{n}')
            rows.append([sname, f'{"graph." + inp if tool != "syng" else "syng.cn"}.{n}', f'{tk[0]}:{tk[1]}', t['wall_sum_h'], f'{old[1]:.3f}', new[0], f'{new[1]:.3f}',
                         f'{float(t["wall_sum_h"]) - old[1] + new[1]:.3f}', f'{float(t["cpu_h"]) - old[2] + new[2]:.3f}', f'{max(float(t["max_rss_mb"]), new[3]):.1f}', f'{new[3]:.1f}'])
with open(f'{out}.time.tsv', 'w') as o:
    o.write('set\tmethod\tr461_total\tr461_wall_sum_h\tr461_genotype_step_h\tvariant_steps\tvariant_genotype_step_h\twall_sum_h\tcpu_h\tmax_rss_mb\tgenotype_step_max_rss_mb\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
log(f'wrote {out}.time.tsv ({len(rows)} rows)')
