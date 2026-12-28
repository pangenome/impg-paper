#!/usr/bin/env python3
"""Per sample and region: impg or COSIGT, who calls both haplotypes right, and why impg is wrong where only COSIGT is right.
Usage: who_is_right.py IMPG EVAL_DIR COSIGT_DIR TY_BED OUT.tsv   (called by cosigt.sh, which makes all inputs)
EVAL_DIR: truth of genotype_score.py. COSIGT_DIR: score-impg/ and score-cosigt/ (genotype_score.py on the same regions), mosaic/cosigt/ (COSIGT calls),
pairs/ (impg genotype --top-n 1000000: SAMPLE = every pair that impg scored, even.STRAIN = the same for even reads without errors from the true
haplotypes, candidates.STRAIN = every candidate alone, without the filters of impg). TY_BED: Ty elements and LTRs of S288C (column ty: their fraction of the region).
A pair is right by the rule of genotype_score.py: each haplotype within 0.001 identity of the best panel haplotype, with at least one contig at a homologous position.
cause, first that holds:
  no_call          impg wrote no call (detail: its reason)
  no_candidate     no pair that impg scored is right (detail: right haplotypes that are no candidate, with anchors and span without the filters)
  equal_score      a right pair has the score of the called pair (9 decimals): the order of the candidates decides
  other_copy       a called haplotype lies outside the homologous intervals of the region (detail: where)
  short_candidate  the interval that impg scores for a right haplotype covers less than 0.9 of its homologous bases (column covered)
  almost_same      a right pair has a lower score, and the called pair loses less than 0.01 of identity (column gap)
  unknown          none of these
impg_bp, cosigt_bp: bp of the region where both haplotypes are right and the called sequences align (both_bp of genotype_score.py).
gap: identity to the true haplotype that the called pair loses against the best panel haplotype, the larger of its two haplotypes.
even_reads: right = impg calls a right pair with even reads, so the real reads cause the loss. wrong or no_call = impg loses without any read error."""
import collections, concurrent.futures, subprocess, sys, time
TOL, SAME, COVER = 0.001, 0.01, 0.9
impg, G, C, bed, out = sys.argv[1:6]
def log(m): print(f'[{time.strftime("%F %T %Z")}] who_is_right: {m}', file=sys.stderr, flush=True)
hap = lambda s: '#'.join(s.split('#')[:2])
def rows(p):
    with open(p) as f: return [l.rstrip('\n').split('\t') for l in f if not l.startswith('#')]
truth = {r[0]: r[1].split(',') for r in rows(f'{C}/score-impg/summary.tsv')[1:]}
status = {t: {(r[0], r[2]): r[4] for r in rows(f'{C}/score-{t}/windows.tsv')[1:]} for t in ('impg', 'cosigt')}
both = {t: {(r[0], r[2]): r[7] for r in rows(f'{C}/score-{t}/windows.tsv')[1:]} for t in ('impg', 'cosigt')}  # bp where both haplotypes are right and covered
if set(status['impg']) != set(status['cosigt']): sys.exit('the two scores have different regions')
I = rows(f'{C}/score-impg/identity.tsv'); H = I[0][2:-1]; ident = {(r[0], r[1]): dict(zip(H, map(float, r[2:-1]))) for r in I[1:]}
windows = sorted({w for _, w in status['impg']}); ltr = collections.defaultdict(set)
for r in rows(bed): ltr[r[0]].update(range(int(r[1]), int(r[2])))
log(f'impg {impg}, {len(truth)} samples, {len(windows)} regions, panel {H}, tolerance {TOL}, almost the same < {SAME}, short candidate < {COVER}, {sum(map(len, ltr.values()))} bp of Ty and LTR')

def homologs(w):
    r = subprocess.run([impg, 'query', '-r', w, '-d', '0', '-o', 'bed', '-a', f'{G}/eval/aln/alignments.paf', '-i', f'{G}/eval/eval.impg', '--sequence-files', f'{G}/eval.fa', '--min-transitive-len', '1', '-t', '1', '-v', '0'], capture_output=True, text=True)
    if r.returncode: raise SystemExit(f'impg query -r {w} exited {r.returncode}: {r.stderr[-2000:]}')
    return w, [(f[0], int(f[1]), int(f[2])) for f in (l.split('\t') for l in r.stdout.splitlines())]
with concurrent.futures.ThreadPoolExecutor(8) as ex: homo = dict(ex.map(homologs, windows))
log('homologous intervals done')

def interval(x):  # path:start-end(strand)
    p, iv = x.rsplit(':', 1); s, e = iv.split('(')[0].split('-'); return p, int(s), int(e)
pieces = lambda x: tuple(interval(y) for y in x.split(';'))  # a called haplotype: one interval, or one per contig where its contig breaks
def pairs(name):  # region -> [(rank, score, [haplotypes], anchors, spans)], region -> reason of the NO_CALL. Reads: first the pair of the mosaic, which picks one of the pairs with the best score
    P, no = collections.defaultdict(list), {}
    for r in rows(f'{C}/pairs/{name}.calls.tsv'):
        w = f'{r[2]}:{r[3]}-{r[4]}'
        if r[-1].startswith('NO_CALL'): no[w] = r[-1][8:]
        else: P[w].append((int(r[0]), float(r[7]), [pieces(x) for x in r[10].split(',')], r[11], r[12]))
    if name in truth:
        for r in rows(f'{C}/mosaic/impg/{name}.mosaic.tsv'): P[f'{r[2]}:{r[3]}-{r[4]}'].sort(key=lambda p: (p[0] != int(r[9]), p[0]))
    return P, no
at_home = lambda w, x: any(p == y[0] and min(e, y[2]) > max(s, y[1]) for p, s, e in homo[w] for y in x)
best = lambda w, t: {h for h, v in ident[w, t].items() if v >= max(ident[w, t].values()) - TOL}
def right(w, pr, T): return any(hap(pr[0][0][0]) in best(w, a) and hap(pr[1][0][0]) in best(w, b) for a, b in (T, T[::-1])) and all(at_home(w, x) for x in pr)
def gap(w, pr, T): return min(max(max(ident[w, t].values()) - ident[w, t][hap(x[0][0])] for x, t in zip(pr, o)) for o in (T, T[::-1]))
def covered(w, x):
    h = [i for i in homo[w] if i[0] in {y[0] for y in x}]; return sum(max(0, min(e, y[2]) - max(s, y[1])) for p, s, e in h for y in x if y[0] == p) / sum(e - s for _, s, e in h)
ty = {w: f'{sum(i in ltr[p] for i in range(x, y)) / (y - x):.3f}' for w in windows for p, x, y in [interval(w)]}
name = lambda pr: ','.join(';'.join(f'{p}:{s}-{e}' for p, s, e in x) for x in pr)
strains = sorted({T[0].split('#')[0] for T in truth.values()})
even = {k: pairs(f'even.{k}') for k in strains}
free = collections.defaultdict(dict)  # (region, haplotype) -> interval -> anchors, span
for k in strains:
    for w, P in pairs(f'candidates.{k}')[0].items():
        for p in P:
            if w in homo and at_home(w, p[2][0]): free[w, hap(p[2][0][0][0])][p[2][0]] = (sum(map(int, p[3].split(';'))), sum(map(float, p[4].split(';'))))
log(f'even reads and candidates of {strains} read')

n, bp, why = (collections.defaultdict(collections.Counter) for _ in range(3))
with open(out, 'w') as o:
    o.write('sample\tregion\tbp\tty\timpg\tcosigt\twho\tcause\tdetail\teven_reads\tgap\tcovered\tcalled_pair\tcalled_score\tright_pair\tright_score\tright_rank\tpairs\tcosigt_pair\timpg_bp\tcosigt_bp\n')
    for s, T in truth.items():
        P, reason = pairs(s); E = even[T[0].split('#')[0]][0]; cos = collections.defaultdict(list)
        for r in rows(f'{C}/mosaic/cosigt/{s}.mosaic.tsv'): cos[f'{r[2]}:{r[3]}-{r[4]}'].append(((r[5], int(r[6]), int(r[7])),))
        for w in windows:
            a, b = status['impg'][s, w], status['cosigt'][s, w]; p, x, y = interval(w); L = y - x
            who = 'not_scored' if a == 'true_haplotype_absent' else {(1, 1): 'both', (1, 0): 'only_impg', (0, 1): 'only_cosigt', (0, 0): 'none'}[a == 'both_correct', b == 'both_correct']
            for t, x, c in (('impg', a, P[w][0][2] if w in P else None), ('cosigt', b, cos.get(w))):
                if c and who != 'not_scored' and right(w, c, T) != (x == 'both_correct'): sys.exit(f'{s} {w}: {t} calls {c}, status {x} of genotype_score.py, but the rule here says the opposite')
            n[s][who] += 1; bp[s][who] += L; f = dict.fromkeys(('cause', 'detail', 'even', 'gap', 'covered', 'called', 'cs', 'right', 'rs', 'rank', 'pairs', 'cosigt'), '')
            if who == 'only_cosigt':
                f['cosigt'] = name(cos[w]); f['even'] = 'no_call' if w not in E else 'right' if right(w, E[w][0][2], T) else 'wrong'
                if w not in P: f['cause'], f['detail'] = 'no_call', reason[w]
                else:
                    c = P[w][0]; R = next((p for p in P[w] if right(w, p[2], T)), None); g = gap(w, c[2], T); v = min(covered(w, i) for i in R[2]) if R else None
                    away = [i for i in c[2] if not at_home(w, i)]
                    if R is None:
                        have = {hap(i[0][0]) for p in P[w] for i in p[2] if at_home(w, i)}
                        lost = [h for h in sorted(set().union(*(best(w, t) for t in T)) - have)]
                        f['cause'], f['detail'] = 'no_candidate', '; '.join(f'{h}: ' + (', '.join(f'{k} anchors span {q:.3f}' for k, q in free[w, h].values()) or 'no unique shared syncmer') for h in lost)
                    elif R[1] == c[1]: f['cause'] = 'equal_score'
                    elif away: f['cause'], f['detail'] = 'other_copy', name(away)
                    else: f['cause'] = 'short_candidate' if v < COVER else 'almost_same' if g < SAME else 'unknown'
                    f.update(gap=f'{g:.5f}', called=name(c[2]), cs=f'{c[1]:.9f}', pairs=str(len(P[w])))
                    if R: f.update(covered=f'{v:.3f}', right=name(R[2]), rs=f'{R[1]:.9f}', rank=str(R[0]))
                why[s][f['cause'], f['even']] += 1
            o.write('\t'.join([s, w, str(L), ty[w], a, b, who, *f.values(), both['impg'][s, w], both['cosigt'][s, w]]) + '\n')
        log(f'{s}: regions {dict(n[s])}, bp {dict(bp[s])}, causes {dict(why[s])}')
log('done')
