#!/usr/bin/env python3
"""Score haplotype calls with COSIGT's benchmark module definitions (cosigt 4b345e6 workflow/rules/benchmark.smk,
scripts/benchmark_prepare.sh, benchmark_qv.sh, compute_qv.cpp run from its edlib 1.2.7 container):
 - sequences come from COSIGT's region FASTA (bedtools/getfasta/CHR/REGION/REGION.fasta.gz), oriented to the reference
   (COSIGT orients them with odgi flip --ref-flips; we reverse-complement a sequence when its reverse complement shares
   more 31-mers with the GRCh38 sequence of the region);
 - truth = the sample's own sequences in that FASTA, scored only when there are exactly 2;
 - QV = compute_qv (edlib NW, -10 log10(max(0.5, edit distance) / alignment length)) for both assignments of the two
   predictions to the two truths, the one with the higher QV sum kept.
Methods: cosigt (the published calls, resources/cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz, rescored here to check our
sequences against the published QVs), graph (05-graph-region.sh), graph.cosigt (05b-graph-cosigt.sh: COSIGT's genotyper on
the impg graph, a diagnostic), syng.old and syng.default (06-syng.sh).
An impg call names CONTIG:START-END; it is scored as the COSIGT sequence of the same contig that overlaps it most. A call
with no overlapping COSIGT sequence is scored on its own interval (from the chromosome partition, oriented by the call's
strand) and flagged own_sequence; a missing call is NO_CALL with QV NA (counted as not high quality).
Rerun and full run (environment FULL=1, user 2026-12-16): samples = FULL_SAMPLES or the 38 samples x 1X, 2X, 5X, 30X
(SAMPLE_1X, SAMPLE_2X, SAMPLE_5X, SAMPLE = 30X), methods cosigt (published table of the sample's depth), cosigt.ours (COSIGT
4b345e6 run to the end on our inputs, 04-cosigt-inputs.sh genotype), graph (16-graph-pair.sh) and syng.default (06-syng.sh).
FAIR=1 (with FULL=1 FULL_SAMPLES=pilot): cosigt, cosigt.ours, and the 32-fair.sh outputs cosigt.fair, graph.fair, graph.wfmash (impg with wfmash) and its .k101, .poa, .both variants
(run on tux06-08, fair/impgwk etc. link to them) and .tux (graph.wfmash rerun on tux09, fair/impgw.tux), graph.det (impg --deterministic, fair/impgd), syng.fair.
Usage: 07-score.py OUT.tsv THREADS REGION_LABEL...   (lambda01; empty label list = every region)"""
import gzip, os, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
W = os.environ.get('SCORE_W', '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human')   # SCORE_W: a mirror on another host (48-score-tux.sh)
R = f'{W}/cosigt-run/results'; RES = f'{W}/scripts/resources'; PART = f'{W}/partitions'
TR = os.environ.get('SCORE_TRUTH', R)   # leave-all-out (cmrg-new, sv-new): COSIGT results of the people's own cohort, for the true haplotypes
EDLIB = f'{W}/containers/1c32008fcf9e1486aedf4d404b226f33.simg'
PILOT = 'HG00438 HG00621 HG00673 HG00733 HG00735'.split()
WHOLE = 'HG00438whole'   # HG00438 realigned from the whole CRAM (03c-whole.sh): truth HG00438, graph calls in graph.whole/
SAMPLES = PILOT + ([WHOLE] if os.path.exists(f'{W}/graph.whole/done') or os.path.exists(f'{W}/syng/chr1/{WHOLE}.old.calls.tsv') else [])
def truth_of(s): return s[:-len('whole')] if s.endswith('whole') else s.split('_')[0]
def gdir(s): return f'{W}/graph.whole' if s.endswith('whole') else f'{W}/graph'
METHODS = ('cosigt', 'graph', 'graph.cosigt', 'syng.old', 'syng.default')
FULL = bool(os.environ.get('FULL'))
EXTRA = dict(x.split('=') for x in os.environ.get('FAIR_EXTRA', '').split())   # METHOD=DIR of W/fair, e.g. the FastGA variants of 40-fastga-variants.sh
F = '/moosefs/guarracino/impg-paper/genotype-human-full'
SYNGD = f'{W}/syng'
if FULL:
    RES = f'{F}/scripts/resources'
    ALL = [l.strip().rsplit('/', 1)[1].replace('.final.cram', '') for l in open(f'{RES}/1000G.hprcy1.txt') if l.strip()]
    SAMPLES = os.environ.get('FULL_SAMPLES', '').split() or [s + ('' if d == '30X' else '_' + d) for s in ALL for d in ('1X', '2X', '5X', '30X')]
    METHODS = ('cosigt', 'cosigt.ours', 'graph', 'syng.default')
    if os.environ.get('COSIGT_MODE'):   # impg genotype cos --cosigt on the impg graphs (23-cosigt-mode-impg-graph.sh)
        METHODS = ('cosigt.ours', 'graph.cosigtmode')
    if os.environ.get('FAIR'):   # 32-fair.sh: COSIGT steps, impg graph path and impg SYNG path rerun with the same threads
        METHODS = ('cosigt', 'cosigt.ours', 'cosigt.fair', 'graph.fair', 'graph.wfmash', 'graph.wfmash.k101', 'graph.wfmash.poa', 'graph.wfmash.both', 'graph.wfmash.tux', 'graph.det', 'syng.fair') + tuple(EXTRA)
    if os.environ.get('SCORE_PUB') == '' or TR != R: METHODS = tuple(m for m in METHODS if m != 'cosigt.ours')   # crossed tests: F holds HG00733 calls from another panel
    SYNGD = f'{F}/syng'
    def gdir(s): return f'{F}/graph'
def depth_of(s): return s.split('_')[1] if '_' in s else '30X'
out_path, threads, labels = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 07-score: {m}", file=sys.stderr, flush=True)
regions = [l.split('\t')[:4] for l in open(os.environ.get('SCORE_BED', f'{RES}/cmrgs_refined.hprcy1.bed'))]   # SCORE_BED, SCORE_PUB: SV benchmark (95-sv-run.sh)
regions = [(c, int(s), int(e), g.strip()) for c, s, e, g in regions]
if labels: regions = [x for x in regions if f'{x[0]}_{x[1]}_{x[2]}' in labels]
pub = {}   # (sample name as in SAMPLES, region) -> published row of the sample's depth
for d in sorted({depth_of(s) for s in SAMPLES if not s.endswith('whole')}) if os.environ.get('SCORE_PUB') != '' else ():   # SCORE_PUB='': no published calls (crossed tests)
    with gzip.open(os.environ.get('SCORE_PUB', f'{RES}/cosigt_locityper_cmrgs_hprcy1_{d}.tsv.gz'), 'rt') as f:
        h = f.readline().rstrip('\n').split('\t')
        for l in f:
            x = dict(zip(h, l.rstrip('\n').split('\t')))
            if 'hap_1_pred' in x: x.update({f'{a}_{i}{b}_cosigt': x[f'{a}_{i}_pred'] for a, b in (('hap', '_pred'), ('QV', '')) for i in (1, 2)})   # leave-all-out table
            s = x['sample'] + ('' if d == '30X' else '_' + d)
            if s in SAMPLES: pub[s, x['region']] = x
def parse_iv(s):
    """CONTIG:START-END[(STRAND)] -> (contig, start, end, strand or None)"""
    st = None
    if s.endswith(')'): s, st = s[:-3], s[-2]
    ctg, iv = s.rsplit(':', 1); a, b = iv.split('-')
    return ctg, int(a), int(b), st
def graph_call(r, s, cosigt_mode=False, fair=False):
    cm = os.environ.get('COSIGT_MODE_DIR', f'{W}/cosigt-mode/impg-graph')   # 23-cosigt-mode-impg-graph.sh OUT
    p = f'{W}/fair/{fair}/{r}/{s}.cos.tsv' if fair else f'{cm}/{r}.{s}.cos.tsv' if cosigt_mode else f'{gdir(s)}/{r}/{s}.cos.tsv'
    done = f'{W}/fair/{fair}/{r}/done' if fair else f'{cm}/{r}.done' if cosigt_mode else f'{gdir(s)}/{r}/' + (f'{s}.done' if FULL else 'done')
    if not os.path.exists(done) or not os.path.exists(p): return None, 'graph path did not finish'
    rows = [x.rstrip('\n').split('\t') for x in open(p) if x.strip()]
    hdr = [x for x in rows if x[0] == '#rank']; calls = [x for x in rows if not x[0].startswith('#')]
    if not hdr or not calls: return None, 'no call row'
    out = []
    for x in calls[0][hdr[0].index('regions')].split(','):
        path, iv = x.rsplit(':', 1); a, rest = iv.split('-'); b, st = rest.rstrip(')').split('(')
        ctg, ps, pe, _ = parse_iv(path)
        out.append((ctg, ps + int(a), ps + int(b), st))
    return out, 'ok'
def graph_cosigt_call(r, s, c=None, fair=False):
    if fair:
        p = f'{W}/fair/cosigt/{r}/{s}/{r}/{r}.cosigt_genotype.tsv'
        if not os.path.exists(f'{W}/fair/cosigt/{r}/done') or not os.path.exists(p): return None, 'cosigt.fair did not finish'
    elif c is not None:   # cosigt.ours: COSIGT's own output on our inputs
        p = f'{F}/cosigt-results/cosigt/{s}/{c}/{r}/{r}.cosigt_genotype.tsv'
        if not os.path.exists(p): return None, 'cosigt.ours did not finish'
    else:
        p = f'{gdir(s)}/{r}/cosigt/{s}/{r}/{r}.cosigt_genotype.tsv'
        if not os.path.exists(f'{gdir(s)}/{r}/cosigt.done') or not os.path.exists(p): return None, 'graph.cosigt did not finish'
    rows = [x.rstrip('\n').split('\t') for x in open(p) if x.strip()]
    if len(rows) < 2: return None, 'no call row'
    h = rows[0]; x = dict(zip(h, rows[1]))
    return [parse_iv(x['haplotype.1']), parse_iv(x['haplotype.2'])], 'ok'
syng_cache = {}
def syng_call(r, s, rule, c):
    # rule 'syng:DIR/SUFFIX' (FAIR_EXTRA, 81-rerun461.sh): W/fair/DIR/CHR/SAMPLE.SUFFIX.calls.tsv
    p = f'{W}/fair/syng/{c}/{s}.default.calls.tsv' if rule == 'fair' else f"{W}/fair/{rule[5:].rsplit('/', 1)[0]}/{c}/{s}.{rule.rsplit('/', 1)[1]}.calls.tsv" if rule.startswith('syng:') else f'{SYNGD}/{c}/{s}.{rule}.calls.tsv'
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
RC = str.maketrans('ACGTN', 'TGCAN')
def orientations(c, r, R=R):
    """name -> '+'/'-': the strand that shares more 31-mers (one every 20 bp) with the GRCh38 sequence of the region. Aligned bp per contig in REGION.bedpe,
    used until 2026-12-24, gave the wrong strand to 100 of 119,879 sequences (contigs with the region in both orientations)"""
    d = {}
    with gzip.open(f'{R}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz', 'rt') as f:
        for l in f:
            if l[0] == '>': n = l[1:].split()[0]; d[n] = []
            else: d[n].append(l.strip().upper())
    d = {n: ''.join(x) for n, x in d.items()}; g = next(x for n, x in d.items() if n.startswith('grch38#')); out = {}
    F, V = ({s[i:i + 31] for i in range(len(s) - 30)} for s in (g, g.translate(RC)[::-1]))
    for n, s in d.items():
        q = [s[i:i + 31] for i in range(0, len(s) - 30, 20)]; p, m = sum(x in F for x in q), sum(x in V for x in q)
        if p + m == 0: raise SystemExit(f'{r}: {n} shares no 31-mer with GRCh38')
        out[n] = '-' if m > p else '+'
    return out
def faidx(fa, name, rc, out):
    seq = subprocess.run(['samtools', 'faidx', fa, name] + (['-i'] if rc else []), check=True, capture_output=True, text=True).stdout
    if not seq.startswith('>'): raise SystemExit(f'samtools faidx {fa} {name}: no sequence')
    h, body = seq.split('\n', 1); open(out, 'w').write(h + '\n' + body.upper())   # CHM13 is soft-masked, compute_qv is case-sensitive
def one_region(reg):
    c, st, en, gene = reg; r = f'{c}_{st}_{en}'
    fa = f'{R}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz'
    rows = []
    if not os.path.exists(f'{fa}.fai'):
        log(f'{r}: COSIGT made no allele FASTA'); return [[m, s, r, gene, 'no_cosigt_fasta'] + ['NA'] * 9 for s in SAMPLES for m in METHODS]
    names = [l.split('\t')[0] for l in open(f'{fa}.fai')]
    ft = f'{TR}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz'; tnames = [l.split('\t')[0] for l in open(f'{ft}.fai')]
    bp = orientations(c, r); bt = bp if TR == R else orientations(c, r, TR)
    ivs = {n: parse_iv(n) for n in names}
    def to_cosigt(ctg, a, b):
        best, bo = None, 0
        for n, (c2, a2, b2, _) in ivs.items():
            if c2 == ctg:
                o = min(b, b2) - max(a, a2)
                if o > bo: best, bo = n, o
        return best
    tmp = tempfile.mkdtemp(dir=TMP); jobs = []; files = {}
    def seqfile(key, maker):
        if key not in files:
            files[key] = f'{tmp}/{len(files)}.fa'; maker(files[key])
        return files[key]
    def cos_file(n, fa=fa, bp=bp): return seqfile((fa, n), lambda o: faidx(fa, n, bp[n] == '-', o))
    def own_file(ctg, a, b, s): return seqfile(('o', ctg, a, b, s), lambda o: faidx(f'{R}/minimap2/{c}/{c}.fasta.gz' if ctg.startswith('grch38#') else f'{PART}/{c}.fa.gz', f'{ctg}:{a + 1}-{b}', s == '-', o))
    for s in SAMPLES:
        truth = sorted(n for n in tnames if n.split('#')[0] == truth_of(s))
        p = pub.get((s if FULL else truth_of(s), r))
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
                call, why = syng_call(r, s, EXTRA[m], c) if m in EXTRA and EXTRA[m].startswith('syng:') else graph_call(r, s, fair=EXTRA[m]) if m in EXTRA else graph_call(r, s, fair='impg') if m == 'graph.fair' else graph_call(r, s, fair='impgd') if m == 'graph.det' else graph_call(r, s, fair={'graph.wfmash': 'impgw', 'graph.wfmash.k101': 'impgwk', 'graph.wfmash.poa': 'impgwp', 'graph.wfmash.both': 'impgwb', 'graph.wfmash.tux': 'impgw.tux'}[m]) if m.startswith('graph.wfmash') else graph_cosigt_call(r, s, fair=True) if m == 'cosigt.fair' else graph_call(r, s) if m == 'graph' else graph_call(r, s, True) if m == 'graph.cosigtmode' else graph_cosigt_call(r, s) if m == 'graph.cosigt' else graph_cosigt_call(r, s, c) if m == 'cosigt.ours' else syng_call(r, s, m.split('.')[1], c)
                if call is None: rows.append(base + ['NO_CALL:' + why] + ['NA'] * 7 + ([p['QV_1_cosigt'], p['QV_2_cosigt']] if p else ['NA', 'NA'])); continue
                preds, pf, how = [], [], []
                for ctg, a, b, st2 in call:
                    n = to_cosigt(ctg, a, b)
                    if n is None: preds.append(f'{ctg}:{a}-{b}({st2})'); pf.append(own_file(ctg, a, b, st2)); how.append('own_sequence')
                    else: preds.append(n); pf.append(cos_file(n)); how.append('cosigt_sequence')
            tf = [cos_file(x, ft, bt) for x in truth]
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
TMP = f'{W}/fair/score/tmp' if os.environ.get('FAIR') else f'{F}/score/tmp' if FULL else f'{W}/score/tmp'
os.makedirs(TMP, exist_ok=True)
log(f'start: {len(regions)} regions, samples {SAMPLES}, {threads} threads')
with ProcessPoolExecutor(threads) as ex: res = list(ex.map(one_region, regions))
with open(out_path, 'w') as o:
    o.write('method\tsample\tregion\tgene\tstatus\tpred_1\tpred_2\ttrue_1\ttrue_2\tpred_source\tQV_1\tQV_2\tQV_1_published_cosigt\tQV_2_published_cosigt\n')
    for rows in res:
        for x in rows: o.write('\t'.join(str(v) for v in x) + '\n')
log(f'end: {sum(len(x) for x in res)} rows to {out_path}')
