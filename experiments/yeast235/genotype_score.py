#!/usr/bin/env python3
"""Score impg genotype-infer mosaics against true haplotypes.
Usage: genotype_score.py IMPG EVAL.paf EVAL.impg EVAL.fa PANEL_HAPLOTYPES.txt OUT_DIR "SAMPLE=MOSAIC.tsv=TRUE1,TRUE2 ..."

EVAL.paf aligns the panel haplotypes and every true haplotype (FastGA, all pairs). For each typed window W of the
mosaics (columns chrom, start, end; genotype-infer may split a partition into parts):
  1. impg query -r W -d 0 gives the homologous intervals of W in every haplotype;
  2. for each true haplotype t, impg query -o paf from t's intervals gives the identity of t to each panel haplotype h (sum of matches / sum of alignment block lengths over the records on h;
     1 when h is t itself); best(t) = maximum over the panel.
Queries pass --min-transitive-len 1, because mosaic windows can be shorter than the 101 bp default minimum.
A mosaic row (phase, window, path, path interval) is correct for t when its haplotype h has identity(t, h) >=
best(t) - 0.001 and its path interval overlaps an interval of W in h (homologous position). A phase is
correct for t when all its rows pass the identity and at least one is correct: a contig without a homologous interval adds no bases.
A window is correct when phase 0 is correct for one true haplotype and phase 1 for the other. Windows where a true
haplotype has no interval are not scored. Windows that genotype-infer wrote as NO_CALL in SAMPLE.calls.tsv (next to
MOSAIC.tsv) are scored as no_call, so the scored bp are all bp of all windows.
bp: a called haplotype counts only on the bases of the window where the called sequence aligns, or where its haplotype has no alignment at all
(both_bp: both haplotypes correct there, one_bp: one). A haplotype split over two contigs of which one is called counts on the part of that contig (user 2026-12-28).
Writes OUT_DIR/identity.tsv, rows.tsv (covered: the parts of the window that count for the row), windows.tsv, summary.tsv."""
import collections, concurrent.futures, os, re, subprocess, sys, tempfile, time

TOL = 0.001
impg, paf, idx, fa, panel_txt, out = sys.argv[1:7]
specs = [x.split('=') for x in sys.argv[7].split()]
def log(m): print(f"[{time.strftime('%F %T %Z')}] genotype_score: {m}", file=sys.stderr, flush=True)
hap = lambda s: '#'.join(s.split('#')[:2])
os.makedirs(out, exist_ok=True)
panel = [l.strip() for l in open(panel_txt) if l.strip()]
truths = sorted({t for _, _, ts in specs for t in ts.split(',')})
log(f'impg {impg}, eval {paf}, panel {panel}, true haplotypes {truths}, samples {[s[0] for s in specs]}, tolerance {TOL}')
mos = {}
for sample, mosaic, ts in specs:
    rows, part = collections.defaultdict(lambda: collections.defaultdict(list)), {}
    for l in open(mosaic):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t'); w = (f[2], int(f[3]), int(f[4]))
        rows[w][f[0]].append((f[5], int(f[6]), int(f[7]))); part[w] = f[1]
    calls, nocall = mosaic.removesuffix('.mosaic.tsv') + '.calls.tsv', {}
    for l in open(calls):
        f = l.rstrip('\n').split('\t')
        if not l.startswith('#') and f[-1].startswith('NO_CALL'): nocall[(f[2], int(f[3]), int(f[4]))] = f[1]
    if set(nocall) & set(rows): sys.exit(f'{sample}: {len(set(nocall) & set(rows))} NO_CALL windows of {calls} also have mosaic rows')
    log(f'{sample}: {len(rows)} windows with mosaic rows, {len(nocall)} NO_CALL windows ({sum(e - s for _, s, e in nocall)} bp) in {calls}')
    mos[sample] = (rows, part, ts.split(','), nocall)
windows = sorted({w for rows, _, _, nc in mos.values() for w in list(rows) + list(nc)})
log(f'{len(windows)} windows in the mosaics and NO_CALL rows')

def run(args, absent_ok=False):
    r = subprocess.run([impg] + args + ['-a', paf, '-i', idx, '--sequence-files', fa, '--min-transitive-len', '1', '-t', '2', '-v', '0'], capture_output=True, text=True)
    if r.returncode != 0:
        if absent_ok and 'not found in index' in r.stderr:  # a sequence without any alignment record has no homolog
            log(f'impg {" ".join(args)}: sequence without alignments, no homologs'); return ''
        raise SystemExit(f'impg {" ".join(args)} exited {r.returncode}: {r.stderr[-2000:]}')
    return r.stdout

def per_window(w):
    c, s, e = w
    proj = collections.defaultdict(list)
    for l in run(['query', '-r', f'{c}:{s}-{e}', '-d', '0', '-o', 'bed'], absent_ok=True).splitlines():
        f = l.split('\t'); proj[hap(f[0])].append((f[0], int(f[1]), int(f[2])))
    aln = [(c, s, e, s, e, True)]  # sequence, start, end, start and end on the window, same strand; the window is its own homolog
    for l in run(['query', '-r', f'{c}:{s}-{e}', '-d', '0', '-o', 'bedpe'], absent_ok=True).splitlines():
        f = l.split('\t'); assert f[3] == c, l; aln.append((f[0], int(f[1]), int(f[2]), int(f[4]), int(f[5]), f[8] == f[9]))
    ident = {}
    for t in truths:
        ivs = proj.get(t, [])
        if not ivs: continue
        with tempfile.NamedTemporaryFile('w', suffix='.bed', dir=out, delete=False) as b:
            for x in ivs: b.write(f'{x[0]}\t{x[1]}\t{x[2]}\n')
        m = collections.defaultdict(lambda: [0, 0])
        for l in run(['query', '-b', b.name, '-d', '0', '-o', 'paf']).splitlines():
            f = l.split('\t'); m[hap(f[0])][0] += int(f[9]); m[hap(f[0])][1] += int(f[10])
        os.unlink(b.name)
        ident[t] = {h: 1.0 if h == t else (m[h][0] / m[h][1] if m[h][1] else 0.0) for h in panel}
    return w, proj, ident, aln

def mask(L, iv):  # one byte per base of the window
    b = bytearray(L)
    for x, y in iv: x, y = max(0, round(x)), min(L, round(y)); b[x:y] = b'\1' * max(0, y - x)
    return int.from_bytes(b, 'big')

def covered(w, rs):  # bases of the window that count for these rows, each alignment cut in proportion
    s, L, A = w[1], w[2] - w[1], res[w][2]; hs = {hap(r[0]) for r in rs}; got = []
    for p, x, y, a, z, fwd in A:
        for r in rs:
            if p == r[0] and min(y, r[2]) > max(x, r[1]):
                k = (z - a) / (y - x); u, v = (max(x, r[1]) - x) * k, (min(y, r[2]) - x) * k
                got.append((a - s + u, a - s + v) if fwd else (z - s - v, z - s - u))
    return mask(L, [(0, L)]) & ~(mask(L, [(a - s, z - s) for p, _, _, a, z, _ in A if hap(p) in hs]) & ~mask(L, got))

def runs(w, m): return ','.join(f'{w[1] + x.start()}-{w[1] + x.end()}' for x in re.finditer(b'\1+', m.to_bytes(w[2] - w[1], 'big')))

res = {}
with concurrent.futures.ThreadPoolExecutor(16) as ex:
    for w, proj, ident, aln in ex.map(per_window, windows):
        res[w] = (proj, ident, aln)
log('identities done')
with open(f'{out}/identity.tsv', 'w') as o:
    o.write('window\ttrue_haplotype\t' + '\t'.join(panel) + '\tbest\n')
    for (c, s, e), (proj, ident, _) in res.items():
        for t, d in ident.items():
            o.write(f'{c}:{s}-{e}\t{t}\t' + '\t'.join(f'{d[h]:.5f}' for h in panel) + f'\t{max(d.values()):.5f}\n')

STATUS = ('both_correct', 'one_correct', 'none_correct', 'not_two_phases', 'no_call')
summ = []
with open(f'{out}/rows.tsv', 'w') as orow, open(f'{out}/windows.tsv', 'w') as ow:
    orow.write('sample\tpartition\tphase\twindow\tpath\tpath_start\tpath_end\thaplotype\tok_true1\tok_true2\tcovered\n')
    ow.write('sample\tpartition\twindow\twindow_bp\tstatus\tphase0\tphase1\tboth_bp\tone_bp\n')
    for sample, (rows, part, T, nocall) in mos.items():
        n, bp = collections.Counter(), collections.Counter()
        for w, phases in rows.items():
            proj, ident, _ = res[w]; c, s, e = w; L = e - s; count = lambda m: m.to_bytes(L, 'big').count(1)
            def near(row, t): return t in ident and hap(row[0]) in ident[t] and ident[t][hap(row[0])] >= max(ident[t].values()) - TOL
            def ok(row, t):
                h = hap(row[0])
                homo = any(x[0] == row[0] and min(x[2], row[2]) > max(x[1], row[1]) for x in proj.get(h, []))
                return near(row, t) and homo
            flags = {ph: [[ok(r, t) for t in T] for r in rs] for ph, rs in phases.items()}
            for ph, rs in phases.items():
                for r, fl in zip(rs, flags[ph]):
                    orow.write(f'{sample}\t{part[w]}\t{ph}\t{c}:{s}-{e}\t{r[0]}\t{r[1]}\t{r[2]}\t{hap(r[0])}\t{fl[0]}\t{fl[1]}\t{runs(w, covered(w, [r]))}\n')
            right = lambda ph, i: all(near(r, T[i]) for r in phases[ph]) and any(f[i] for f in flags[ph])
            both = one_bp = 0
            if any(t not in ident for t in T): status = 'true_haplotype_absent'
            elif sorted(phases) != ['0', '1']: status = 'not_two_phases'
            else:
                a = right('0', 0) and right('1', 1)
                b = right('0', 1) and right('1', 0)
                one = [covered(w, phases[ph]) for ph in '01' if right(ph, 0) or right(ph, 1)]
                status = 'both_correct' if a or b else 'one_correct' if one else 'none_correct'
                if a or b: both, one_bp = count(one[0] & one[1]), count(one[0] ^ one[1])
                elif one: one_bp = count(one[0] | one[-1])
            n[status] += 1; bp[status] += L; bp['both_bp'] += both
            ow.write(f"{sample}\t{part[w]}\t{c}:{s}-{e}\t{L}\t{status}\t{','.join(sorted({hap(r[0]) for r in phases.get('0', [])}))}\t{','.join(sorted({hap(r[0]) for r in phases.get('1', [])}))}\t{both}\t{one_bp}\n")
        for w, pt in nocall.items():
            ident, (c, s, e) = res[w][1], w
            status = 'true_haplotype_absent' if any(t not in ident for t in T) else 'no_call'
            n[status] += 1; bp[status] += e - s
            ow.write(f"{sample}\t{pt}\t{c}:{s}-{e}\t{e - s}\t{status}\t\t\t0\t0\n")
        scored, sbp = sum(n[k] for k in STATUS), sum(bp[k] for k in STATUS)
        summ.append([sample, ','.join(T), len(rows), n['true_haplotype_absent'], bp['true_haplotype_absent'], scored, n['both_correct'], n['one_correct'],
                     n['none_correct'], n['not_two_phases'], n['no_call'], sbp, bp['both_bp'], f"{bp['both_bp'] / sbp:.4f}" if sbp else 'NA', bp['both_correct']])
        log(f'{sample}: windows {dict(n)}; bp {dict(bp)}')
with open(f'{out}/summary.tsv', 'w') as o:
    o.write('sample\ttrue_haplotypes\twindows_called\twindows_true_absent\tbp_true_absent\twindows_scored\tboth_correct\tone_correct\tnone_correct\t'
            'not_two_phases\tno_call\tscored_bp\tboth_correct_bp\tboth_correct_bp_fraction\tboth_correct_whole_window_bp\n')
    for r in summ: o.write('\t'.join(map(str, r)) + '\n')
log('done')
