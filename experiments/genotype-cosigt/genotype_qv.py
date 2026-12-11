#!/usr/bin/env python3
"""Sequence-level score of genotype calls, as in COSIGT (Bolognini et al. 2026, Methods "Leave-zero-out: CMRGs").
Usage: genotype_qv.py IMPG EVAL.paf EVAL.impg EVAL.fa PANEL_HAPLOTYPES.txt OUT_DIR "SAMPLE=MOSAIC.tsv=TRUE1,TRUE2 ..."
Same inputs as genotype_score.py. For each window W of the mosaics:
  - impg query -r W -d 0 on the eval alignment gives the intervals of W in every haplotype (the homologous intervals
    genotype_score.py uses); the sequence of W in haplotype h is the concatenation, in coordinate order, of its intervals
    on the contig of h that holds most of them (bp), so a paralogous hit elsewhere does not enter it;
  - the called sequence of a phase is, row by row, the intervals of W in the row's path that overlap the row's path
    interval, clipped to it: the called sequence and the true one share the projection boundaries, so a call of the true
    haplotype scores QVmax whatever the coordinates the tool reports;
  - QV(a, b) = -10 log10(max(0.5, D) / S), D and S the edit distance and alignment length of an edlib global alignment
    (COSIGT compute_qv.cpp), taking the better of b and its reverse complement;
  - QVpred = the better of the two phase-to-truth pairings (highest sum), per truth haplotype;
  - QVmax(t) = max over panel haplotypes h of QV(t, sequence of W in h): the best the panel offers; QVfrac = QVpred / QVmax.
Writes OUT_DIR/qv_windows.tsv (one row per sample, window, truth haplotype) and OUT_DIR/qv_summary.tsv."""
import collections, concurrent.futures, math, os, re, subprocess, sys, time
import edlib

impg, paf, idx, fa, panel_txt, out = sys.argv[1:7]
specs = [x.split('=') for x in sys.argv[7].split()]
def log(m): print(f"[{time.strftime('%F %T %Z')}] genotype_qv: {m}", file=sys.stderr, flush=True)
hap = lambda s: '#'.join(s.split('#')[:2])
os.makedirs(out, exist_ok=True)
panel = [l.strip() for l in open(panel_txt) if l.strip()]
log(f'impg {impg}, eval {paf}, panel {panel}, samples {[s[0] for s in specs]}')

fai = {l.split('\t')[0]: (int(l.split('\t')[1]), int(l.split('\t')[2]), int(l.split('\t')[3]), int(l.split('\t')[4])) for l in open(fa + '.fai')}
fd = os.open(fa, os.O_RDONLY)   # os.pread: no shared file offset across worker processes
def seq(name, s, e):
    if name not in fai: raise SystemExit(f'{name} is not in {fa}.fai')
    L, off, lb, lw = fai[name]
    if not 0 <= s <= e <= L: raise SystemExit(f'{name}:{s}-{e} outside 0-{L}')
    a, b = off + s // lb * lw + s % lb, off + e // lb * lw + e % lb
    return os.pread(fd, b - a, a).replace(b'\n', b'').decode().upper()
RC = str.maketrans('ACGTN', 'TGCAN')
rc = lambda x: x.translate(RC)[::-1]
def qv(a, b):
    """Better of b and its reverse complement; the reverse complement is aligned with the forward edit distance as bound."""
    if not a or not b: return 0.0
    best = None
    for bb in (b, rc(b)):
        r = edlib.align(a, bb, mode='NW', task='path', k=-1 if best is None else best[0])
        if r['editDistance'] < 0: continue
        S = sum(int(n) for n in re.findall(r'(\d+)[=XIDM]', r['cigar']))
        if best is None or r['editDistance'] < best[0]: best = (r['editDistance'], S)
    return -10 * math.log10(max(0.5, best[0]) / best[1])

mos = {}
for sample, mosaic, ts in specs:
    rows = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(mosaic):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t'); w = (f[2], int(f[3]), int(f[4]))
        rows[w][f[0]].append((f[5], int(f[6]), int(f[7])))
    mos[sample] = (rows, ts.split(','))
windows = sorted({w for rows, _ in mos.values() for w in rows})
truths = sorted({t for _, ts in mos.values() for t in ts})
log(f'{len(windows)} windows, true haplotypes {truths}')

def run(args):
    r = subprocess.run([impg] + args + ['-a', paf, '-i', idx, '--sequence-files', fa, '--min-transitive-len', '1', '-t', '2', '-v', '0'], capture_output=True, text=True)
    if r.returncode != 0:
        if 'not found in index' in r.stderr: return ''
        raise SystemExit(f'impg {" ".join(args)} exited {r.returncode}: {r.stderr[-2000:]}')
    return r.stdout
def project(w):
    c, s, e = w
    iv = collections.defaultdict(list)
    for l in run(['query', '-r', f'{c}:{s}-{e}', '-d', '0', '-o', 'bed']).splitlines():
        f = l.split('\t'); iv[f[0]].append((int(f[1]), int(f[2])))
    return {k: sorted(v) for k, v in iv.items()}
def hapseq(proj):
    bp = collections.defaultdict(dict)
    for k, v in proj.items(): bp[hap(k)][k] = sum(b - a for a, b in v)
    return {h: ''.join(seq(k, a, b) for a, b in proj[k]) for h, d in bp.items() for k in [max(d, key=d.get)]}
def per_window(w):
    proj = project(w); hs = hapseq(proj)
    qmax = {t: max((qv(hs[t], hs[h]) for h in panel if h in hs and h != t), default=0.0) if t in hs else None for t in truths}
    for t in truths:   # a truth haplotype in the panel matches itself exactly
        if t in hs and t in panel: qmax[t] = qv(hs[t], hs[t])
    return w, proj, hs, qmax
res = {}
with concurrent.futures.ProcessPoolExecutor(32) as ex:
    for w, proj, hs, qmax in ex.map(per_window, windows, chunksize=1):
        res[w] = (proj, hs, qmax)
log('true and panel sequences and QVmax done')

def score(job):
    sample, w = job
    rows, T = mos[sample]; proj, hs, qmax = res[w]
    if any(t not in hs for t in T) or sorted(rows[w]) != ['0', '1']: return sample, w, None
    clip = lambda p, s, e: ''.join(seq(p, max(a, s), min(b, e)) for a, b in proj.get(p, []) if min(b, e) > max(a, s))
    called = {ph: ''.join(clip(p, s, e) for p, s, e in sorted(rows[w][ph], key=lambda r: (r[0], r[1]))) for ph in '01'}
    q = {(ph, t): qv(hs[t], called[ph]) for ph in '01' for t in T}
    a, b = (q[('0', T[0])], q[('1', T[1])]), (q[('0', T[1])], q[('1', T[0])])
    pred = a if sum(a) >= sum(b) else b
    return sample, w, [(T[i], pred[i], qmax[T[i]]) for i in (0, 1)]
jobs = [(s, w) for s, (rows, _) in mos.items() for w in rows]
summ = collections.defaultdict(list)
with open(f'{out}/qv_windows.tsv', 'w') as o, concurrent.futures.ProcessPoolExecutor(32) as ex:
    o.write('sample\twindow\twindow_bp\ttrue_haplotype\tqv_pred\tqv_max\tqv_frac\n')
    for sample, (c, s, e), r in ex.map(score, jobs, chunksize=1):
        if r is None: continue
        for t, p, m in r:
            fr = p / m if m else float('nan')
            o.write(f'{sample}\t{c}:{s}-{e}\t{e - s}\t{t}\t{p:.3f}\t{m:.3f}\t{fr:.4f}\n')
            summ[sample].append((e - s, p, m, fr))
with open(f'{out}/qv_summary.tsv', 'w') as o:
    o.write('sample\thaplotype_calls\tmedian_qv_pred\tmean_qv_pred\tmedian_qv_max\tfrac_qv_pred_gt33\tfrac_qvfrac_ge0.8\tbp_frac_qvfrac_ge0.8\n')
    for sample, v in summ.items():
        n = len(v); med = lambda a: sorted(a)[len(a) // 2]
        ok = [x for x in v if not math.isnan(x[3])]
        o.write(f'{sample}\t{n}\t{med([x[1] for x in v]):.2f}\t{sum(x[1] for x in v) / n:.2f}\t{med([x[2] for x in v]):.2f}\t'
                f'{sum(x[1] > 33 for x in v) / n:.4f}\t{sum(x[3] >= 0.8 for x in ok) / len(ok):.4f}\t'
                f'{sum(x[0] for x in ok if x[3] >= 0.8) / sum(x[0] for x in ok):.4f}\n')
        log(f'{sample}: {n} haplotype calls scored')
log('done')
