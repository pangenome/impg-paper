#!/usr/bin/env python3
"""Per sample and region: why COSIGT is wrong, and how much of the region the called sequences of each program cover.
Usage: why_cosigt.py IMPG EVAL_DIR COSIGT_DIR OUT.tsv   (after cosigt.sh, same inputs as who_is_right.py)
genotype_score.py counts the whole region as right when the called sequence is right at a homologous position, also when it covers a part of the region.
cause (COSIGT wrong, first that holds): no_call. no_candidate = no right pair among the pairs that COSIGT scored (sorted_combos), detail = the right haplotypes that it left out:
  split = no contig of the haplotype aligns to both the first and the last 1,000 bp of the region, short = one does, but not to the first and the last base, which COSIGT asks for,
  covers = one does in our alignments, and COSIGT, which makes its own with minimap2, still left it out, pair = each true haplotype has a right sequence, but the two are not in one pair. lower_score = a right pair is there with a lower score.
impg_cover, cosigt_cover: fraction of the bp of the region where each of the two called sequences aligns, or where its haplotype has no alignment at all."""
import collections, concurrent.futures, glob, gzip, subprocess, sys
impg, G, C, out = sys.argv[1:5]; TOL, END = 0.001, 1000
hap = lambda s: '#'.join(s.split('#')[:2])
def rows(p): return [l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#')]
truth = {r[0]: r[1].split(',') for r in rows(f'{C}/score-impg/summary.tsv')[1:]}
status = {t: {(r[0], r[2]): r[4] for r in rows(f'{C}/score-{t}/windows.tsv')[1:]} for t in ('impg', 'cosigt')}
I = rows(f'{C}/score-impg/identity.tsv'); H = I[0][2:-1]; ident = {(r[0], r[1]): dict(zip(H, map(float, r[2:-1]))) for r in I[1:]}
windows = sorted({w for _, w in status['impg']})
def span(w): c, r = w.rsplit(':', 1); s, e = map(int, r.split('-')); return c, s, e
def query(w):  # alignments of the region: sequence, start, end, start and end on the region
    r = subprocess.run([impg, 'query', '-r', w, '-d', '0', '-o', 'bedpe', '-a', f'{G}/eval/aln/alignments.paf', '-i', f'{G}/eval/eval.impg', '--sequence-files', f'{G}/eval.fa', '--min-transitive-len', '1', '-t', '1', '-v', '0'], capture_output=True, text=True)
    if r.returncode: raise SystemExit(f'impg query -r {w} exited {r.returncode}: {r.stderr[-1000:]}')
    F = [l.split('\t') for l in r.stdout.splitlines() if not l.startswith('#')]; assert all(f[3] == span(w)[0] for f in F), w
    c, s, e = span(w); return w, [(f[0], int(f[1]), int(f[2]), int(f[4]), int(f[5]), f[8] == f[9]) for f in F] + [(c, s, e, s, e, True)]   # the region is its own homolog
with concurrent.futures.ThreadPoolExecutor(16) as ex: aln = dict(ex.map(query, windows))
print(f'{len(windows)} regions, {sum(map(len, aln.values()))} alignments', file=sys.stderr)
def on_region(w, seq, s, e):  # bp of the region under the part s-e of a sequence, each alignment cut in proportion
    b = set()
    for p, x, y, a, z, fwd in aln[w]:
        if p != seq or min(e, y) <= max(s, x): continue
        k = (z - a) / (y - x); u, v = (max(s, x) - x) * k, (min(e, y) - x) * k
        b.update(range(int(a + u), round(a + v)) if fwd else range(int(z - v), round(z - u)))
    return b
allh = {}
def of_hap(w, h):
    if (w, h) not in allh: allh[w, h] = set().union(*(range(a, z) for p, _, _, a, z, _ in aln[w] if hap(p) == h), ())
    return allh[w, h]
def cover(w, pr):
    _, s, e = span(w); bad = set()
    for h in {hap(x[0]) for x in pr}:   # a haplotype called twice covers with either call
        got = set().union(*(on_region(w, *x) for x in pr if hap(x[0]) == h)); bad |= of_hap(w, h) - got
    return 1 - len(bad) / (e - s)
def ends(w, h):  # rule of COSIGT (bedpe_merge_filter.sh): one contig from the first to the last base of the region
    _, s, e = span(w); k = min(END, (e - s) // 2); on = lambda q: {p for p, _, _, a, z, _ in aln[w] if hap(p) == h and q(a, z)}
    return 'covers' if on(lambda a, z: a <= s) & on(lambda a, z: z >= e) else 'short' if on(lambda a, z: a < s + k) & on(lambda a, z: z > e - k) else 'split'
at_home = lambda w, x: any(p == x[0] and min(e, x[2]) > max(s, x[1]) for p, s, e, *_ in aln[w])
best = lambda w, t: {h for h, v in ident[w, t].items() if v >= max(ident[w, t].values()) - TOL}
def right(w, pr, T): return any(hap(pr[0][0]) in best(w, a) and hap(pr[1][0]) in best(w, b) for a, b in (T, T[::-1])) and all(at_home(w, x) for x in pr)
def combos(s, w):
    c, a, e = span(w); c = c.split('#')[-1]; r = f'{c}_{a}_{e}'; F = glob.glob(f'{C}/run/results/cosigt/{s}/{c}/{r}/{r}.sorted_combos.tsv.gz')
    iv = lambda x: (x.rsplit(':', 1)[0], *map(int, x.rsplit(':', 1)[1].split('-')))
    return [(iv(f[0]), iv(f[1])) for f in (l.rstrip('\n').split('\t') for l in gzip.open(F[0], 'rt').readlines()[1:])] if F else []
with open(out, 'w') as o:
    o.write('sample\tregion\tbp\timpg\tcosigt\tcause\tdetail\tright_rank\tpairs\timpg_cover\tcosigt_cover\n')
    for s, T in truth.items():
        call = {t: collections.defaultdict(list) for t in ('impg', 'cosigt')}
        for t in call:
            for r in rows(f'{C}/mosaic/{t}/{s}.mosaic.tsv'): call[t][f'{r[2]}:{r[3]}-{r[4]}'].append((r[5], int(r[6]), int(r[7])))
        for w in windows:
            a, b = status['impg'][s, w], status['cosigt'][s, w]; _, x, y = span(w); cause = detail = rank = ''; P = []
            if a == 'true_haplotype_absent': continue
            if b != 'both_correct':
                P = combos(s, w); R = next((i for i, p in enumerate(P, 1) if right(w, p, T)), None)
                if b == 'no_call': cause = 'no_call'
                elif R: cause, rank = 'lower_score', R
                else:
                    have = {hap(i[0]) for p in P for i in p if at_home(w, i)}; lost = [t for t in T if not best(w, t) & have]
                    cause = 'no_candidate'; detail = min((min(ends(w, h) for h in best(w, t)) for t in lost), key=['split', 'short', 'covers'].index, default='pair')
            k = {t: f'{cover(w, call[t][w]):.4f}' if call[t].get(w) else '' for t in call}
            o.write('\t'.join(map(str, (s, w, y - x, a, b, cause, detail, rank, len(P) or '', k['impg'], k['cosigt']))) + '\n')
        print(s, 'done', file=sys.stderr)
