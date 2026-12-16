#!/usr/bin/env python3
"""Time and memory of every step of the pilot rerun (lambda01), impg 4c9ab4f1 graph and SYNG paths and COSIGT 4b345e6.
Sources: impg steps under GNU time (wall s, user s, system s, peak RSS KiB): GRAPH/*/steps.tsv (query), prep.steps.tsv
(bwa-mem2 index), SAMPLE.steps.tsv (bwa_gfainject, project, cos), IDX/steps.tsv (impg index), W/syng/CHR/steps.tsv (SYNG
index, pilot), F/syng/CHR/steps.tsv (map, genotype-infer). COSIGT genotype steps (PGGB to cosigt, this rerun) under GNU time
through apptainer-time.sh (cosigt-run/time.genotype.calls.tsv). COSIGT inputs shared by all three methods (minimap2, impg 0.3.3
projection, read recruitment; the impg graph path uses COSIGT's PAFs, contigs and reads, the SYNG path COSIGT's reads): wall
time per step from the pilot's Snakemake benchmark files, CPU time and peak RSS from GNU time around each Snakemake run.
CPU = user + system.
Writes OUT.steps.tsv (tool, phase, step, scope, sample, runs, wall_h, cpu_h, max_rss_gb) and OUT.totals.tsv (method,
component, sample, wall_h, cpu_h, max_rss_gb).
Usage: 19-time.py OUT_PREFIX   (lambda01)"""
import collections, glob, os, re, sys
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; F = '/moosefs/guarracino/impg-paper/genotype-human-full'
PILOT = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split(); out = sys.argv[1]
rec = []   # tool, phase, step, scope, sample, wall s, cpu s, rss GB
def gnu(path, tool, phase, scope, sample, cols):   # cols: index of name, wall, user, sys, rss (KiB); the exit code follows the name
    for l in open(path):
        x = l.rstrip('\n').split('\t'); n, w, u, s, m = (x[i] for i in cols); rc = x[cols[0] + 1]
        if rc != '0': raise SystemExit(f'{path}: exit {rc} in {l}')
        yield n, float(w), float(u) + float(s), int(m) / 2**20
for f in glob.glob(f'{F}/graph/*/steps.tsv'):
    for n, w, c, m in gnu(f, 'impg', 'graph', 'region', 'all', (1, 3, 4, 5, 6)): rec.append(('impg graph path', 'impg', n, 'region', 'all', w, c, m))
for f in glob.glob(f'{F}/graph/*/prep.steps.tsv'):
    for n, w, c, m in gnu(f, 'impg', 'graph', 'region', 'all', (1, 3, 4, 5, 6)): rec.append(('impg graph path', 'impg', n, 'region', 'all', w, c, m))
for f in glob.glob(f'{F}/graph/*/HG*.steps.tsv'):
    s = os.path.basename(f).split('.')[0]
    for n, w, c, m in gnu(f, 'impg', 'graph', 'sample', s, (1, 3, 4, 5, 6)): rec.append(('impg graph path', 'impg', n, 'sample-region', s, w, c, m))
for n, w, c, m in gnu(f'{F}/impg-index/steps.tsv', 'impg', 'graph', 'chromosome', 'all', (0, 2, 3, 4, 5)): rec.append(('impg graph path', 'impg', 'index', 'chromosome', 'all', w, c, m))
for f in glob.glob(f'{W}/syng/chr*/steps.tsv'):
    for n, w, c, m in gnu(f, 'impg', 'syng', 'chromosome', 'all', (0, 2, 3, 4, 5)):
        if n.endswith('.syng'): rec.append(('impg SYNG path', 'impg', 'syng_index', 'chromosome', 'all', w, c, m))
for f in glob.glob(f'{F}/syng/chr*/steps.tsv'):
    for n, w, c, m in gnu(f, 'impg', 'syng', 'sample', None, (0, 2, 3, 4, 5)):
        s, st = n.split('.', 1)
        if s in PILOT: rec.append(('impg SYNG path', 'impg', st, 'sample-chromosome', s, w, c, m))
# COSIGT inputs shared with impg (pilot, 12-12): per-step wall time from the Snakemake benchmark files (they hold no CPU time
# or RSS for most short jobs), and CPU and peak RSS from GNU time around the whole Snakemake run (time.graph.1-2, time.reads.1-2;
# time.reads.3 is the whole-CRAM check sample only)
bench = {}
for d in sorted(glob.glob(f'{W}/cosigt-run/benchmarks.*.*'), key=lambda d: (d.rsplit('.', 2)[1], int(d.rsplit('.', 1)[1]))):
    if '.genotype.' in d: continue
    for f in os.listdir(d): bench[f] = (d.rsplit('.', 2)[1], f'{d}/{f}')
for f, (phase, p) in bench.items():
    m = re.match(r'(.+)\.([a-z0-9_]+)\.benchmark\.txt$', f) or re.match(r'([a-z0-9_]+)\.benchmark\.txt$', f)
    if m is None: raise SystemExit(f'benchmark name {f}')
    step = m.group(2) if m.re.groups == 2 else m.group(1); first = f.split('.')[0]
    if first.startswith(('HG', 'NA')) and first not in PILOT: continue   # the whole-CRAM check sample
    l = open(p).read().splitlines(); x = dict(zip(l[0].split('\t'), l[-1].split('\t')))
    rec.append(('COSIGT inputs (shared)', 'cosigt', step, 'sample-region' if first in PILOT else 'region', first if first in PILOT else 'all', float(x['s']), float('nan'), float('nan')))
runs = {}
for ph, att in (('graph', (1, 2)), ('reads', (1, 2))):
    w = c = m = 0.0
    for a in att:
        x = {}
        for l in open(f'{W}/cosigt-run/time.{ph}.{a}.txt'):
            k, _, v = l.strip().rpartition(': '); x[k] = v
        e = [float(v) for v in x['Elapsed (wall clock) time (h:mm:ss or m:ss)'].split(':')]
        w += e[0] * 3600 + e[1] * 60 + e[2] if len(e) == 3 else e[0] * 60 + e[1]
        c += float(x['User time (seconds)']) + float(x['System time (seconds)']); m = max(m, int(x['Maximum resident set size (kbytes)']) / 2**20)
    runs[ph] = (w, c, m)
# COSIGT genotype phase (this rerun): every apptainer call under GNU time (apptainer-time.sh), rule from the command line
RULES = [('pggb_construct', r'\bpggb\s'), ('odgi_dissimilarity', r'odgi similarity'), ('odgi_utils', r'odgi (view|paths)'), ('bwamem2_index', r'bwa-mem2 index'),
         ('bwamem2_mem_samtools_sort', r'bwa-mem2 mem'), ('gfainject_inject', r'\bgfainject\s'), ('gafpack_coverage', r'\bgafpack\s'), ('panplexity_filter', r'\bpanplexity\s'),
         ('filter_nodes', r'coverage_outliers'), ('make_clusters', r'cluster\.r'), ('cosigt_genotype', r'\bcosigt\s+\\?\s*-p\s')]
L = f'{W}/cosigt-run/time.genotype.calls.tsv'
cmd = dict(l.rstrip('\n').split('\t', 1) for l in open(f'{L}.cmd'))
for l in open(L):
    x = l.rstrip('\n').split('\t')
    if len(x) != 6 or x[0] not in cmd: raise SystemExit(f'{L}: bad row {l}')
    if x[5] != '0': continue   # a call killed or failed; Snakemake reruns it (--keep-going), the rerun is counted
    body = cmd[x[0]].split(' bash -c ', 1)[-1]
    step = next((n for n, rx in RULES if re.search(rx, body)), None)
    if step is None: raise SystemExit(f'no rule for COSIGT call {x[0]}: {body[:300]}')
    sm = re.search(r'/(HG\d{5}|NA\d{5})/', body); s = sm.group(1) if sm and step in ('bwamem2_mem_samtools_sort', 'gfainject_inject', 'gafpack_coverage', 'cosigt_genotype') else 'all'
    rec.append(('COSIGT genotype', 'cosigt', step, 'sample-region' if s != 'all' else 'region', s, float(x[1]), float(x[2]) + float(x[3]), int(x[4]) / 2**20))
agg = collections.defaultdict(lambda: [0, 0.0, 0.0, 0.0])
for t, _, n, sc, s, w, c, m in rec:
    for key in ((t, n, sc, s), (t, n, sc, 'sum')) if s != 'all' else ((t, n, sc, 'all'),):
        a = agg[key]; a[0] += 1; a[1] += w; a[2] += c; a[3] = max(a[3], m)
with open(f'{out}.steps.tsv', 'w') as o:
    o.write('tool\tstep\tscope\tsample\truns\twall_h\tcpu_h\tmax_rss_gb\n')
    for k in sorted(agg): a = agg[k]; o.write(f'{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{a[0]}\t{a[1] / 3600:.3f}\t{a[2] / 3600:.3f}\t{a[3]:.2f}\n')
# totals per method. All three use COSIGT's inputs: the impg graph path its PAFs, filtered contigs and recruited reads, the SYNG
# path its recruited reads, whose kfilt step needs the region alleles of COSIGT's graph phase.
need = {'impg graph path': ['impg graph path'], 'impg SYNG path': ['impg SYNG path'], 'COSIGT': ['COSIGT genotype']}
with open(f'{out}.totals.tsv', 'w') as o:
    o.write('method\tcomponent\tsample\twall_h\tcpu_h\tmax_rss_gb\n')
    for ph, (w, c, m) in runs.items():
        o.write(f"all three (COSIGT inputs, shared)\tCOSIGT {ph} phase, whole Snakemake run (pilot, 12-12)\tall\t{w / 3600:.3f}\t{c / 3600:.3f}\t{m:.2f}\n")
    for meth, tools in need.items():
        for t in tools:
            for part, sel in (('per region or chromosome, once', lambda s: s == 'all'), ('per sample', lambda s: s != 'all')):
                for s in (['all'] if part.startswith('per region') else PILOT + ['sum']):
                    r = [x for x in rec if x[0] == t and sel(x[4]) and (s in ('all', 'sum') or x[4] == s)]
                    o.write(f"{meth}\t{t}: {part}\t{s}\t{sum(x[5] for x in r) / 3600:.3f}\t{sum(x[6] for x in r) / 3600:.3f}\t{max([x[7] for x in r], default=0):.2f}\n")
print(open(f'{out}.totals.tsv').read(), file=sys.stderr)
