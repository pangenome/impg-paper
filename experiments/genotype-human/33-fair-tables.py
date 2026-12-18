#!/usr/bin/env python3
"""Tables of the fair run (32-fair.sh), from 07-score.py output (FAIR=1) and the GNU time steps tables.
High quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, NO_CALL = 2 calls that are not high quality.
Halves: position in the sorted region list (cosigt-mode/regions.txt), 0-based even = 'even', odd = 'odd'.
Writes OUT.accuracy.tsv (method x half x sample), OUT.pairs.tsv (each method against cosigt.fair, cosigt.ours, graph.fair and the published calls:
same haplotype pair, both right, only method, only comparator, neither), OUT.time.tsv (tool x step: jobs, wall-sum s, CPU-sum s,
max wall s, max peak RSS MB), OUT.time_totals.tsv (tool x part: per region or chromosome, per sample, all) and OUT.shared_time.tsv
(steps shared by all methods, COSIGT's minimap2 and read recruitment rules of the pilot run, Snakemake benchmark files, the last
attempt of each job, COSIGT's thread settings).
Usage: 33-fair-tables.py SCORE.tsv STEPS_DIR[=SUFFIX][,STEPS_DIR=SUFFIX...] OUT_PREFIX"""
import collections, csv, glob, re, statistics, sys, time
score, steps, out = sys.argv[1:4]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 33-fair-tables: {m}', file=sys.stderr, flush=True)
regs = [l.strip() for l in open('/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/cosigt-mode/regions.txt')]
half = {r: ('even' if i % 2 == 0 else 'odd') for i, r in enumerate(regs)}
rows = [r for r in csv.DictReader(open(score), delimiter='\t') if not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta']
log(f'{len(rows)} scored method-sample-region rows, {len(regs)} regions')
num = lambda q: float(q) if q not in ('NA', '', 'None') else None
hq = lambda q: num(q) is not None and num(q) > 33
order = ['cosigt_published_QV', 'cosigt', 'cosigt.ours', 'cosigt.fair', 'graph.fair', 'graph.wfmash', 'graph.wfmash.k101', 'graph.wfmash.poa', 'graph.wfmash.both', 'graph.wfmash.tux', 'graph.det', 'syng.fair']
cells = collections.defaultdict(list)
for r in rows:
    ms = [r['method']] + (['cosigt_published_QV'] if r['method'] == 'cosigt' else [])
    for m in ms:
        src = ('QV_1_published_cosigt', 'QV_2_published_cosigt') if m == 'cosigt_published_QV' else ('QV_1', 'QV_2')
        for h in ('all', half[r['region']]):
            for s in ('all', r['sample']): cells[m, h, s] += [num(r[c]) for c in src]
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('method\thalf\tsample\thaplotype_qvs\thigh_qv\thigh_frac\tno_call_qvs\tmean_qv\tmedian_qv\n')
    for k in sorted(cells, key=lambda k: (order.index(k[0]), ['all', 'even', 'odd'].index(k[1]), k[2] != 'all', k[2])):
        v = cells[k]; q = [x for x in v if x is not None]; h = sum(x > 33 for x in q)
        o.write(f'{k[0]}\t{k[1]}\t{k[2]}\t{len(v)}\t{h}\t{h / len(v):.4f}\t{len(v) - len(q)}\t{statistics.mean(q) if q else float("nan"):.2f}\t{statistics.median(q) if q else float("nan"):.2f}\n')
by = {(r['method'], r['sample'], r['region']): r for r in rows}
with open(f'{out}.pairs.tsv', 'w') as o:
    o.write('method\tcomparator\thalf\tsample_regions\tsame_pair\tboth_right\tonly_method\tonly_comparator\tneither\n')
    for m in order[2:]:
        for comp in ('cosigt.fair', 'cosigt.ours', 'graph.fair', 'cosigt_published'):
            if m == comp: continue
            c = collections.defaultdict(collections.Counter)
            for (mm, s, reg), r in by.items():
                if mm != m: continue
                p = by.get(('cosigt' if comp == 'cosigt_published' else comp, s, reg))
                if p is None: continue
                a = hq(r['QV_1']) and hq(r['QV_2'])
                b = hq(p['QV_1']) and hq(p['QV_2']) if comp != 'cosigt_published' else hq(p['QV_1_published_cosigt']) and hq(p['QV_2_published_cosigt'])
                same = r['status'] == p['status'] == 'ok' and sorted([r['pred_1'], r['pred_2']]) == sorted([p['pred_1'], p['pred_2']])
                for h in ('all', half[reg]): c[h][(a, b)] += 1; c[h]['same'] += same
            for h in ('all', 'even', 'odd'):
                x = c[h]; n = sum(v for k, v in x.items() if k != 'same')
                o.write(f"{m}\t{comp}\t{h}\t{n}\t{x['same']}\t{x[(True, True)]}\t{x[(True, False)]}\t{x[(False, True)]}\t{x[(False, False)]}\n")
st = collections.defaultdict(list); part = {}
for sd in steps.split(','):   # DIR or DIR=SUFFIX (SUFFIX appended to the tool name, e.g. the tux runs)
    d, sfx = (sd.split('=') + [''])[:2]
    for f in glob.glob(f'{d}/*.tsv'):
      for l in open(f):
        tool, key, s, step, rc, wall, user, sys_, rss = l.rstrip('\n').split('\t'); tool += sfx
        if rc != '0': log(f'non-zero step kept in the sums: {l.strip()}')
        step = 'bwa' if step.startswith('bwa.c') else step
        st[tool, step].append((float(wall), float(user) + float(sys_), int(rss) / 1024))
        part[tool, step] = 'index' if '_' not in key and tool != 'syng' else 'per_sample' if s != '-' else 'per_region'
with open(f'{out}.time.tsv', 'w') as o:
    o.write('tool\tpart\tstep\tjobs\twall_sum_s\tcpu_sum_s\tmax_wall_s\tmax_rss_mb\n')
    for k in sorted(st, key=lambda k: (k[0], ['index', 'per_region', 'per_sample'].index(part[k]))):
        v = st[k]; o.write(f'{k[0]}\t{part[k]}\t{k[1]}\t{len(v)}\t{sum(x[0] for x in v):.1f}\t{sum(x[1] for x in v):.1f}\t{max(x[0] for x in v):.1f}\t{max(x[2] for x in v):.1f}\n')
with open(f'{out}.time_totals.tsv', 'w') as o:
    o.write('tool\tpart\tsteps\twall_sum_h\tcpu_sum_h\tmax_rss_mb\n')
    for tool in sorted({k[0] for k in st}):
        for p in ('index', 'per_region', 'per_sample', 'all'):
            v = [x for k in st if k[0] == tool and (p == 'all' or part[k] == p) for x in st[k]]
            if v: o.write(f'{tool}\t{p}\t{len(v)}\t{sum(x[0] for x in v) / 3600:.3f}\t{sum(x[1] for x in v) / 3600:.3f}\t{max(x[2] for x in v):.1f}\n')
bm = {}
for d in sorted(glob.glob('/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/cosigt-run/benchmarks.*.*'), key=lambda d: (d.split('.')[-2], int(d.split('.')[-1]))):
    if d.split('.')[-2] not in ('graph', 'reads'): continue
    for f in glob.glob(f'{d}/*.benchmark.txt'): bm[f.split('/')[-1]] = f   # a later attempt replaces an earlier one
shared = {'minimap2_align_batches': 'alignment', 'merge_paf_per_region': 'alignment', 'pansnspec_target': 'alignment', 'make_alignment_bed': 'recruitment',
          'samtools_fasta_mapped': 'recruitment', 'samtools_fasta_unmapped': 'recruitment', 'meryl_buil_reference_db': 'recruitment',
          'meryl_build_alleles_db_meryl_difference_kfilt_index': 'recruitment', 'kfilt_filter_unmapped': 'recruitment'}
sh = collections.defaultdict(list)
for name, f in bm.items():
    rule = re.sub(r'\.benchmark\.txt$', '', name).split('.')[-1]
    if rule not in shared: continue
    v = open(f).read().splitlines()[1].split('\t'); g = lambda i: None if v[i] == 'NA' else float(v[i])
    sh[rule].append((g(0), g(9), g(2)))
with open(f'{out}.shared_time.tsv', 'w') as o:
    o.write('part\trule\tjobs\twall_sum_s\tcpu_sum_s\tcpu_na\tmax_wall_s\tmax_rss_mb\trss_na\n')
    for rule in sorted(sh, key=lambda r: (shared[r], r)):
        v = sh[rule]; cpu = [x[1] for x in v if x[1] is not None]; rss = [x[2] for x in v if x[2] is not None]
        o.write(f'{shared[rule]}\t{rule}\t{len(v)}\t{sum(x[0] for x in v):.1f}\t{sum(cpu):.1f}\t{len(v) - len(cpu)}\t{max(x[0] for x in v):.1f}\t{max(rss) if rss else "NA"}\t{len(v) - len(rss)}\n')
lay = collections.Counter()   # job logs: '[time] start TOOL KIND KEY: 8 threads, CPUs X' (not the set -x echo); a rerun runner overwrites the logs of its core set
for f in glob.glob(f"{steps.split(',')[0]}/../logs/*/*.log"):
    for l in open(f):
        m = re.match(r'\[[^]]+\] start (\w+) (\w+) (\S+): \d+ threads, CPUs ([0-9,-]+)', l)
        if m: lay[m.group(1), m.group(2), m.group(4)] += 1
with open(f'{out}.layout.tsv', 'w') as o:
    o.write('tool\tkind\tcpus\tjobs\n')
    for k in sorted(lay): o.write('\t'.join(k) + f'\t{lay[k]}\n')
for f in ('accuracy', 'pairs', 'time', 'time_totals', 'shared_time', 'layout'): log(f'{out}.{f}.tsv:\n' + open(f'{out}.{f}.tsv').read())
