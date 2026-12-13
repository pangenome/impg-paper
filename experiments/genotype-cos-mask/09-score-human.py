#!/usr/bin/env python3
"""Score haplotype calls with COSIGT's benchmark module definitions (cosigt 4b345e6 workflow/rules/benchmark.smk,
scripts/benchmark_prepare.sh, benchmark_qv.sh, compute_qv.cpp run from its edlib 1.2.7 container):
 - sequences come from COSIGT's region FASTA (bedtools/getfasta/CHR/REGION/REGION.fasta.gz), oriented to the reference
   (COSIGT orients them with odgi flip --ref-flips; we reverse-complement a sequence when most of its aligned bp in
   COSIGT's unfiltered impg projection, REGION.bedpe.gz, are on the minus strand);
 - truth = the sample's own sequences in that FASTA, scored only when there are exactly 2;
 - QV = compute_qv (edlib NW, -10 log10(max(0.5, edit distance) / alignment length)) for both assignments of the two
   predictions to the two truths, the one with the higher QV sum kept.
Methods: cosigt (the published calls, resources/cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz, rescored here to check our
sequences against the published QVs), graph (05-graph-region.sh), graph.cosigt (05b-graph-cosigt.sh: COSIGT's genotyper on
the impg graph, a diagnostic), syng.old and syng.default (06-syng.sh).
An impg call names CONTIG:START-END; it is scored as the COSIGT sequence of the same contig that overlaps it most. A call
with no overlapping COSIGT sequence is scored on its own interval (from the chromosome partition, oriented by the call's
strand) and flagged own_sequence; a missing call is NO_CALL with QV NA (counted as not high quality).
Copy of genotype-human/07-score.py for the genotype-cos-mask holdout: methods cosigt, graph (impg 8590983, genotype-human),
graph.cosigt (genotype-human), graph.base and graph.mask (08-human.sh: impg genotype cos without and with the node mask,
calls in genotype-cos-mask/human/REGION/SAMPLE.{base,mask}.cos.tsv); impg's NO_CALL row (regions '.') is a NO_CALL.
Usage: 09-score-human.py OUT.tsv THREADS REGION_LABEL...   (lambda01; empty label list = every region)"""
import gzip, os, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'
R = f'{W}/cosigt-run/results'; RES = f'{W}/scripts/resources'; PART = f'{W}/partitions'
EDLIB = f'{W}/containers/1c32008fcf9e1486aedf4d404b226f33.simg'
PILOT = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
WHOLE = 'HG00438whole'   # HG00438 realigned from the whole CRAM (03c-whole.sh): truth HG00438, graph calls in graph.whole/
SAMPLES = PILOT
def truth_of(s): return s[:-len('whole')] if s.endswith('whole') else s
def gdir(s): return f'{W}/graph.whole' if s.endswith('whole') else f'{W}/graph'
METHODS = ('cosigt', 'graph', 'graph.cosigt', 'graph.base', 'graph.mask')
WM = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-cos-mask/human'
out_path, threads, labels = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 07-score: {m}", file=sys.stderr, flush=True)
regions = [l.split('\t')[:4] for l in open(f'{RES}/cmrgs_refined.hprcy1.bed')]
regions = [(c, int(s), int(e), g.strip()) for c, s, e, g in regions]
if labels: regions = [x for x in regions if f'{x[0]}_{x[1]}_{x[2]}' in labels]
pub = {}
with gzip.open(f'{RES}/cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz', 'rt') as f:
    h = f.readline().rstrip('\n').split('\t')
    for l in f:
        x = dict(zip(h, l.rstrip('\n').split('\t')))
        if x['sample'] in PILOT: pub[x['sample'], x['region']] = x
def parse_iv(s):
    """CONTIG:START-END[(STRAND)] -> (contig, start, end, strand or None)"""
    st = None
    if s.endswith(')'): s, st = s[:-3], s[-2]
    ctg, iv = s.rsplit(':', 1); a, b = iv.split('-')
    return ctg, int(a), int(b), st
def graph_call(r, s, m='graph'):
    p, done = (f'{gdir(s)}/{r}/{s}.cos.tsv', f'{gdir(s)}/{r}/done') if m == 'graph' else (f'{WM}/{r}/{s}.{m.split(".")[1]}.cos.tsv', f'{WM}/{r}/done')
    if not os.path.exists(done) or not os.path.exists(p): return None, 'graph path did not finish'
    rows = [x.rstrip('\n').split('\t') for x in open(p) if x.strip()]
    hdr = [x for x in rows if x[0] == '#rank']; calls = [x for x in rows if not x[0].startswith('#')]
    if not hdr or not calls: return None, 'no call row'
    if calls[0][hdr[0].index('regions')] == '.': return None, 'impg NO_CALL row'
    out = []
    for x in calls[0][hdr[0].index('regions')].split(','):
        path, iv = x.rsplit(':', 1); a, rest = iv.split('-'); b, st = rest.rstrip(')').split('(')
        ctg, ps, pe, _ = parse_iv(path)
        out.append((ctg, ps + int(a), ps + int(b), st))
    return out, 'ok'
def graph_cosigt_call(r, s):
    p = f'{gdir(s)}/{r}/cosigt/{s}/{r}/{r}.cosigt_genotype.tsv'
    if not os.path.exists(f'{gdir(s)}/{r}/cosigt.done') or not os.path.exists(p): return None, 'graph.cosigt did not finish'
    rows = [x.rstrip('\n').split('\t') for x in open(p) if x.strip()]
    if len(rows) < 2: return None, 'no call row'
    h = rows[0]; x = dict(zip(h, rows[1]))
    return [parse_iv(x['haplotype.1']), parse_iv(x['haplotype.2'])], 'ok'
syng_cache = {}
def syng_call(r, s, rule, c):
    p = f'{W}/syng/{c}/{s}.{rule}.calls.tsv'
    if p not in syng_cache:
        d = {}
        if os.path.exists(p):
            hdr = None
            for l in open(p):
                x = l.rstrip('\n').split('\t')
                if x[0] == '#rank': hdr = ['rank'] + x[1:]; continue
                if l.startswith('#'): continue
                y = dict(zip(hdr, x)); key = f"{c}_{y['start']}_{y['end']}"
                if y['rank'] != '1' or key in d: continue
                d[key] = y
        syng_cache[p] = d
    y = syng_cache[p].get(r)
    if y is None: return None, 'no call row'
    if y['status'] != 'PASS' or y['regions'] in ('', '.', 'NA'): return None, f"status {y['status']}"
    return [parse_iv(v) for v in y['regions'].split(',')], 'ok'
def orientations(c, r):
    """name -> '+'/'-' by aligned bp in COSIGT's unfiltered projection (bedpe: query cols 1-3, strand col 9 or 10)"""
    bp = {}
    with gzip.open(f'{R}/impg/{c}/{r}/{r}.bedpe.gz', 'rt') as f:
        for l in f:
            x = l.rstrip('\n').split('\t')
            st = next((v for v in x[8:] if v in '+-'), None)
            if st is None: raise SystemExit(f'{r}: no strand in bedpe row {x}')
            k = (x[0], st); bp[k] = bp.get(k, 0) + int(x[2]) - int(x[1])
    return bp
def faidx(fa, name, rc, out):
    seq = subprocess.run(['samtools', 'faidx', fa, name] + (['-i'] if rc else []), check=True, capture_output=True, text=True).stdout
    if not seq.startswith('>'): raise SystemExit(f'samtools faidx {fa} {name}: no sequence')
    open(out, 'w').write(seq)
def one_region(reg):
    c, st, en, gene = reg; r = f'{c}_{st}_{en}'
    fa = f'{R}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz'
    rows = []
    if not os.path.exists(f'{fa}.fai'):
        log(f'{r}: COSIGT made no allele FASTA'); return [[m, s, r, gene, 'no_cosigt_fasta'] + ['NA'] * 9 for s in SAMPLES for m in METHODS]
    names = [l.split('\t')[0] for l in open(f'{fa}.fai')]
    bp = orientations(c, r)
    def strand(n):
        if n.startswith('grch38#'): return '+'
        ctg = n.rsplit(':', 1)[0]; p, m = bp.get((ctg, '+'), 0), bp.get((ctg, '-'), 0)
        if p + m == 0: raise SystemExit(f'{r}: {n} has no projection record')
        return '-' if m > p else '+'
    ivs = {n: parse_iv(n) for n in names}
    def to_cosigt(ctg, a, b):
        best, bo = None, 0
        for n, (c2, a2, b2, _) in ivs.items():
            if c2 == ctg:
                o = min(b, b2) - max(a, a2)
                if o > bo: best, bo = n, o
        return best
    tmp = tempfile.mkdtemp(dir=f'{WM}.score-tmp'); jobs = []; files = {}
    def seqfile(key, maker):
        if key not in files:
            files[key] = f'{tmp}/{len(files)}.fa'; maker(files[key])
        return files[key]
    def cos_file(n): return seqfile(('c', n), lambda o: faidx(fa, n, strand(n) == '-', o))
    def own_file(ctg, a, b, s): return seqfile(('o', ctg, a, b, s), lambda o: faidx(f'{R}/minimap2/{c}/{c}.fasta.gz' if ctg.startswith('grch38#') else f'{PART}/{c}.fa.gz', f'{ctg}:{a + 1}-{b}', s == '-', o))
    for s in SAMPLES:
        truth = sorted(n for n in names if n.split('#')[0] == truth_of(s))
        p = pub.get((truth_of(s), r))
        for m in METHODS:
            base = [m, s, r, gene]
            if len(truth) != 2:
                rows.append(base + [f'truth_{len(truth)}_haplotypes'] + ['NA'] * 7 + ([p['QV_1_cosigt'], p['QV_2_cosigt']] if p else ['NA', 'NA'])); continue
            if m == 'cosigt':
                if p is None: rows.append(base + ['not_in_published_table'] + ['NA'] * 9); continue
                preds = [p['hap_1_pred_cosigt'], p['hap_2_pred_cosigt']]
                miss = [x for x in preds if x not in ivs]
                if miss: rows.append(base + ['published_name_not_in_our_fasta:' + ','.join(miss)] + preds + ['NA'] * 7); continue
                pf = [cos_file(x) for x in preds]; how = ['cosigt_name', 'cosigt_name']
            else:
                call, why = graph_cosigt_call(r, s) if m == 'graph.cosigt' else graph_call(r, s, m)
                if call is None: rows.append(base + ['NO_CALL:' + why] + ['NA'] * 7 + ([p['QV_1_cosigt'], p['QV_2_cosigt']] if p else ['NA', 'NA'])); continue
                preds, pf, how = [], [], []
                for ctg, a, b, st2 in call:
                    n = to_cosigt(ctg, a, b)
                    if n is None: preds.append(f'{ctg}:{a}-{b}({st2})'); pf.append(own_file(ctg, a, b, st2)); how.append('own_sequence')
                    else: preds.append(n); pf.append(cos_file(n)); how.append('cosigt_sequence')
            tf = [cos_file(x) for x in truth]
            k = len(jobs); jobs += [(pf[0], tf[0]), (pf[1], tf[1]), (pf[0], tf[1]), (pf[1], tf[0])]
            rows.append(base + ['ok', preds[0], preds[1], truth[0], truth[1], ','.join(how), k, None] + ([p['QV_1_cosigt'], p['QV_2_cosigt']] if p else ['NA', 'NA']))
    if jobs:
        lst = f'{tmp}/pairs.txt'; open(lst, 'w').write(''.join(f'{a}\t{b}\n' for a, b in jobs))
        qv = subprocess.run(['apptainer', 'exec', '-B', W, EDLIB, 'bash', '-c', f'set -euo pipefail; while IFS=$\'\\t\' read -r a b; do compute_qv "$a" "$b"; done < {lst}'],
                            check=True, capture_output=True, text=True).stdout.split()
        if len(qv) != len(jobs): raise SystemExit(f'{r}: {len(qv)} QVs for {len(jobs)} pairs')
        for x in rows:
            if x[4] == 'ok':
                k = x[10]; a1, a2, b1, b2 = (float(v) for v in qv[k:k + 4])
                q1, q2 = (a1, a2) if a1 + a2 >= b1 + b2 else (b1, b2)
                x[10], x[11] = f'{q1:.4f}', f'{q2:.4f}'
    subprocess.run(['rm', '-rf', tmp], check=True)
    log(f'{r} ({gene}): {sum(x[4] == "ok" for x in rows)} of {len(rows)} method-sample rows scored, {len(jobs)} alignments')
    return rows
os.makedirs(f'{WM}.score-tmp', exist_ok=True)
log(f'start: {len(regions)} regions, samples {SAMPLES}, {threads} threads')
with ThreadPoolExecutor(threads) as ex: res = list(ex.map(one_region, regions))
with open(out_path, 'w') as o:
    o.write('method\tsample\tregion\tgene\tstatus\tpred_1\tpred_2\ttrue_1\ttrue_2\tpred_source\tQV_1\tQV_2\tQV_1_published_cosigt\tQV_2_published_cosigt\n')
    for rows in res:
        for x in rows: o.write('\t'.join(str(v) for v in x) + '\n')
log(f'end: {sum(len(x) for x in res)} rows to {out_path}')
