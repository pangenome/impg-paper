#!/usr/bin/env python3
"""QV of genotype calls exactly as COSIGT's benchmark computes it (COSIGT 4b345e6 workflow/rules/benchmark.smk:19-146,
scripts/benchmark_prepare.sh, scripts/benchmark_qv.sh, scripts/compute_qv.cpp; Bolognini et al. 2026 Methods
"Leave-zero-out: CMRGs" and "Leave-all-out: CMRGs"), applied to COSIGT, impg d98a430 and impg PR calls alike.

Sequences: every predicted and true haplotype is a path of the region's truth graph (COSIGT TARGET=graph on the panel plus
BBF, 11-cosigt-truth.sh), oriented to the reference with `odgi flip --ref-flips` and spelled with `odgi paths -f`
(benchmark.smk:49-58, done by cosigt_qv.sh). A path is one haplotype's whole allele of the region: impg query of the
region, blocks merged within 200 kb, kept when they span both 1 kb flanks (rules/impg.smk:64-78).
Predicted: COSIGT's haplotype.1/2 allele names. For impg, each phase's mosaic rows are mapped to the path of the same
contig whose interval overlaps them; a phase whose rows map to several paths takes the path with the most overlapping bp
(counted as 'mosaic'), a phase with no overlapping path is scored with the called interval itself (counted as
'outside_graph'); both counts are reported.
True: the sample's own paths (benchmark_prepare.sh:76-93), exactly two required, else the sample-region is 'missing'.
The homozygous S288C positive control has one path, the reference interval, used twice (COSIGT would mark it 'missing').
QV: compute_qv(pred, true) = -10 log10(max(0.5, D) / S), edlib global alignment (compute_qv.cpp); the pairing with the
higher sum is kept (benchmark_qv.sh:69-90). QVmax(t) = max over the genotyping graph's paths p of compute_qv(p, t); QVfrac =
(QV1 + QV2) / (QVmax1 + QVmax2) (benchmark_qv.sh:41-59, 95-100), computed here for every sample.
Regions where COSIGT cannot build the genotyping graph (no assembly spans both flanks) are excluded and counted.

Usage: cosigt_qv.py prepare FLIPPED_DIR GENO_RESULTS[,GENO_RESULTS...] BED PANEL_FA OUT_DIR TOOL=SAMPLE=CALLS ...
       cosigt_qv.py assemble OUT_DIR
CALLS is cosigt:RESULTS_DIR[,RESULTS_DIR...] or an impg mosaic TSV. prepare writes OUT_DIR/seq/*.fa, OUT_DIR/pairs.tsv (pred
file, true file) and OUT_DIR/plan.json; cosigt_qv.sh runs compute_qv on pairs.tsv into OUT_DIR/qv.tsv; assemble writes
OUT_DIR/qv_regions.tsv and OUT_DIR/qv_summary.tsv."""
import collections, hashlib, json, os, statistics, sys, time

def log(m): print(f"[{time.strftime('%F %T %Z')}] cosigt_qv: {m}", file=sys.stderr, flush=True)
TRUTH = {'sim': ('BBF', 2), 'sra': ('AIS', 2), 'pos.AIS': ('AIS', 2), 'pos.S288C': ('S288C', 1)}
def truth_of(sample):
    for k, v in TRUTH.items():
        if sample.startswith(k + '.'): return v
    raise SystemExit(f'no truth rule for sample {sample}')

def read_fasta(path):
    seqs, name = {}, None
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'): name = l[1:].split()[0]; seqs[name] = []
        elif name is None: raise SystemExit(f'{path}: sequence before the first header')
        else: seqs[name].append(l)
    return {k: ''.join(v).upper() for k, v in seqs.items()}

def fai_names(path):
    return [l.split('\t')[0] for l in open(path)]

def interval(name):
    contig, iv = name.rsplit(':', 1); s, e = iv.split('-'); return contig, int(s), int(e)

def prepare(flipped_dir, geno, bed, panel_fa, out, specs):
    global PFA
    os.makedirs(f'{out}/seq', exist_ok=True)
    regions, excluded = [], []
    for l in open(bed):
        c, s, e = l.split('\t')[:3]; r = f'{c}_{s}_{e}'
        gs = [x for x in (f'{d}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz.fai' for d in geno.split(',')) if os.path.exists(x)]
        if len(gs) > 1: raise SystemExit(f'{r}: genotyping graph in more than one results directory: {gs}')
        if not gs: excluded.append((r, 'no genotyping graph (no assembly spans both flanks)')); continue
        g, f = gs[0], f'{flipped_dir}/{r}.flipped.fasta'
        if not os.path.exists(f): excluded.append((r, 'no truth graph')); continue
        regions.append((c, int(s), int(e), r, g, f))
    log(f'{len(regions)} regions kept, {len(excluded)} excluded: ' + '; '.join(f'{r} {why}' for r, why in excluded))
    calls = collections.defaultdict(dict)   # (tool, sample) -> region -> {'0': rows, '1': rows} or ('cosigt', h1, h2)
    for tool, sample, src in specs:
        if src.startswith('cosigt:'):
            for c, s, e, r, _, _ in regions:
                fs = [x for x in (f'{d}/cosigt/{sample}/{c}/{r}/{r}.cosigt_genotype.tsv' for d in src[7:].split(',')) if os.path.exists(x)]
                if len(fs) > 1: raise SystemExit(f'{r} {sample}: COSIGT call in more than one results directory: {fs}')
                if not fs: continue
                f = fs[0]
                rows = [x.rstrip('\n').split('\t') for x in open(f)]
                calls[(tool, sample)][r] = ('names', rows[1][rows[0].index('haplotype.1')], rows[1][rows[0].index('haplotype.2')])
        else:
            want = {f'S288C#0#{c}:{s}-{e}': r for c, s, e, r, _, _ in regions}
            for l in open(src):
                if l.startswith('#'): continue
                x = l.rstrip('\n').split('\t'); w = f'{x[2]}:{x[3]}-{x[4]}'
                if w not in want: continue
                d = calls[(tool, sample)].setdefault(want[w], ('rows', {'0': [], '1': []}))
                d[1][x[0]].append((x[5], int(x[6]), int(x[7]), x[8]))
        log(f'{tool} {sample}: calls in {len(calls[(tool, sample)])} of {len(regions)} regions')
    panel = None
    files, pairs, plan, counts = {}, set(), [], collections.Counter()
    def seqfile(seq):
        h = hashlib.sha1(seq.encode()).hexdigest()
        if h not in files:
            with open(f'{out}/seq/{h}.fa', 'w') as o: o.write(f'>{h}\n{seq}\n')
            files[h] = len(seq)
        return h
    for c, s, e, r, g, f in regions:
        paths = read_fasta(f); offered = fai_names(g)
        missing = [p for p in offered if p not in paths]
        if missing: raise SystemExit(f'{r}: genotyping-graph paths absent from the truth graph: {missing}')
        offered_h = {p: seqfile(paths[p]) for p in offered}
        for (tool, sample), byr in calls.items():
            who, n = truth_of(sample)
            tnames = sorted(p for p in paths if p.split('#')[0] == who)
            if len(tnames) != n: counts[(tool, sample, 'missing_truth')] += 1; continue
            if n == 1: tnames = tnames * 2
            if r not in byr: counts[(tool, sample, 'no_call')] += 1; continue
            call = byr[r]
            if call[0] == 'names':
                for p in call[1:]:
                    if p not in paths: raise SystemExit(f'{r} {tool} {sample}: COSIGT allele {p} not in the truth graph')
                pred = [paths[call[1]], paths[call[2]]]; how = ['path', 'path']
            else:
                pred, how = [], []
                for ph in '01':
                    rows = call[1][ph]
                    if not rows: break
                    ov = collections.Counter()
                    for path, ps, pe, st in rows:
                        for p in paths:
                            pc, a, b = interval(p)
                            if pc == path and min(b, pe) > max(a, ps): ov[p] += min(b, pe) - max(a, ps)
                    if ov:
                        pred.append(paths[ov.most_common(1)[0][0]]); how.append('mosaic' if len(ov) > 1 else 'path')
                    else:
                        if PFA is None: PFA = read_fasta(panel_fa)
                        seq = ''.join(PFA[p][ps:pe] if st == '+' else PFA[p][ps:pe][::-1].translate(str.maketrans('ACGTN', 'TGCAN')) for p, ps, pe, st in rows)
                        pred.append(seq); how.append('outside_graph')
                if len(pred) != 2: counts[(tool, sample, 'not_two_phases')] += 1; continue
            ph = [seqfile(x) for x in pred]; th = [seqfile(paths[t]) for t in tnames]
            for a in ph:
                for b in th: pairs.add((a, b))
            for t in th:
                for p in offered_h.values(): pairs.add((p, t))
            for k in how: counts[(tool, sample, 'pred_' + k)] += 1
            counts[(tool, sample, 'scored')] += 1
            plan.append({'tool': tool, 'sample': sample, 'region': r, 'bp': e - s, 'pred': ph, 'true': th, 'truth_names': tnames,
                         'panel': list(offered_h.values()), 'how': how})
    with open(f'{out}/pairs.tsv', 'w') as o:
        for a, b in sorted(pairs): o.write(f'{out}/seq/{a}.fa\t{out}/seq/{b}.fa\n')
    json.dump({'plan': plan, 'excluded': excluded, 'counts': [[*k, v] for k, v in counts.items()]}, open(f'{out}/plan.json', 'w'))
    log(f'{len(files)} distinct sequences, {len(pairs)} compute_qv pairs, {len(plan)} sample-regions')
    for k, v in sorted(counts.items()): log(f'count {k[0]} {k[1]} {k[2]}: {v}')

def assemble(out):
    d = json.load(open(f'{out}/plan.json'))
    qv = {}
    for l in open(f'{out}/qv.tsv'):
        a, b, q = l.rstrip('\n').split('\t')
        qv[(os.path.basename(a)[:-3], os.path.basename(b)[:-3])] = float(q)
    rows = []
    with open(f'{out}/qv_regions.tsv', 'w') as o:
        o.write('tool\tsample\tregion\tregion_bp\tQV_1_pred\tQV_2_pred\tQV_1_max\tQV_2_max\tQVfrac\tpred_kind\n')
        for p in d['plan']:
            (p1, p2), (t1, t2) = p['pred'], p['true']
            a1, a2, b1, b2 = qv[(p1, t1)], qv[(p2, t2)], qv[(p1, t2)], qv[(p2, t1)]
            q1, q2, u1, u2 = (a1, a2, t1, t2) if a1 + a2 >= b1 + b2 else (b1, b2, t2, t1)
            m1, m2 = max(qv[(x, u1)] for x in p['panel']), max(qv[(x, u2)] for x in p['panel'])
            fr = (q1 + q2) / (m1 + m2) if m1 + m2 > 0 else 0.0
            rows.append((p['tool'], p['sample'], p['region'], p['bp'], q1, q2, m1, m2, fr))
            o.write(f"{p['tool']}\t{p['sample']}\t{p['region']}\t{p['bp']}\t{q1:.4f}\t{q2:.4f}\t{m1:.4f}\t{m2:.4f}\t{fr:.4f}\t{','.join(p['how'])}\n")
    tools = sorted({r[0] for r in rows}); samples = sorted({r[1] for r in rows})
    by = collections.defaultdict(dict)
    for r in rows: by[(r[0], r[1])][r[2]] = r
    with open(f'{out}/qv_summary.tsv', 'w') as o:
        o.write('sample\ttool\tset\tregions\tmedian_QV_pred\tmedian_QV_max\tbp_frac_QVfrac_ge_0.8\n')
        for s in samples:
            common = set.intersection(*(set(by[(t, s)]) for t in tools))
            for t in tools:
                for name, keep in (('own', set(by[(t, s)])), ('common', common)):
                    v = [by[(t, s)][k] for k in keep]
                    if not v: o.write(f'{s}\t{t}\t{name}\t0\tNA\tNA\tNA\n'); continue
                    med = lambda xs: statistics.median(xs)
                    o.write(f"{s}\t{t}\t{name}\t{len(v)}\t{med([x[4] for x in v] + [x[5] for x in v]):.2f}\t{med([x[6] for x in v] + [x[7] for x in v]):.2f}\t"
                            f"{sum(x[3] for x in v if x[8] >= 0.8) / sum(x[3] for x in v):.4f}\n")
    log(f'{len(rows)} sample-regions assembled')

PFA = None
if sys.argv[1] == 'prepare':
    prepare(*sys.argv[2:7], [x.split('=', 2) for x in sys.argv[7:]])
elif sys.argv[1] == 'assemble':
    assemble(sys.argv[2])
else:
    raise SystemExit(f'unknown mode {sys.argv[1]}')
