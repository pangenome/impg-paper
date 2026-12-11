#!/usr/bin/env python3
"""Alignment statistics of one PAF between the haplotypes of a PanSN set. Usage: paf_stats.py PAF SPECIES.tsv FAI OUT_PREFIX
A haplotype is SAMPLE#HAP; the chromosomes of a contig are the chrN names in it after SAMPLE#HAP# (chrV_2 -> chrV,
chrVIII_chrXII -> chrVIII and chrXII, a fused contig of CIH#1); a record is on the same chromosome when the two sets share one.
The PAF holds most alignments in both directions (A on B and B on A): aligned bp counts both.
Aligned bp of a record = PAF column 11 (alignment block length). Records within one haplotype are counted and left out.
Writes OUT_PREFIX.hap_pairs.tsv (every pair of haplotypes of different samples: records, aligned bp, aligned bp on the
same chromosome, bp of each haplotype covered by the pair's records, union of intervals), OUT_PREFIX.species_pairs.tsv
(the same summed per pair of species), OUT_PREFIX.offchrom.tsv (records between different chromosomes with aligned bp
>= 10,000), OUT_PREFIX.offchrom_bins.tsv (off-chromosome records and aligned bp by
record length), OUT_PREFIX.kud_cover.tsv (per S288C#0 chromosome, bp covered by each S. kudriavzevii haplotype and by any)."""
import collections, re, sys, time
paf, spf, fai, out = sys.argv[1:5]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] paf_stats {paf}: {m}", file=sys.stderr, flush=True)
sp = dict(l.rstrip('\n').split('\t') for l in open(spf) if l.strip())
order = {h: i for i, h in enumerate(sp)}  # species file order: S. cerevisiae, S. paradoxus, S. kudriavzevii
L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
hap = lambda s: '#'.join(s.split('#')[:2])
chrom = lambda s: set(re.findall(r'chr[A-Za-z]+', s.split('#')[2]))
rec, bp, same = collections.Counter(), collections.Counter(), collections.Counter()
iv, ivs = collections.defaultdict(list), collections.defaultdict(list)  # ivs: same-chromosome records only; (hap pair, side hap) -> intervals as (contig, start, end)
off, n, nself, ndir = [], 0, 0, collections.Counter()
EDGES = [1000, 5000, 10000, float('inf')]; ob = [[0, 0] for _ in EDGES]  # off-chromosome records and aligned bp by length
for l in open(paf):
    f = l.split('\t', 12); n += 1
    q, t = f[0], f[5]; hq, ht = hap(q), hap(t)
    if hq not in sp or ht not in sp: sys.exit(f'paf_stats: haplotype of {q} or {t} missing from {spf}')
    if hq == ht: nself += 1; continue
    # pair key in species-file order, so S. cerevisiae comes first
    (a, sa, ea, ca), (b, sb, eb, cb) = sorted([(hq, int(f[2]), int(f[3]), q), (ht, int(f[7]), int(f[8]), t)], key=lambda x: order[x[0]])
    ndir['first->second' if a == hq else 'second->first'] += 1
    k = (a, b); blen = int(f[10])
    rec[k] += 1; bp[k] += blen
    if chrom(ca) & chrom(cb): same[k] += blen; ivs[(k, a)].append((ca, sa, ea)); ivs[(k, b)].append((cb, sb, eb))
    else:
        i = next(i for i, x in enumerate(EDGES) if blen < x); ob[i][0] += 1; ob[i][1] += blen
        if blen >= 10000: off.append((ca, sa, ea, cb, sb, eb, f[4], blen, int(f[9]), f[11], k, a, b))
    iv[(k, a)].append((ca, sa, ea)); iv[(k, b)].append((cb, sb, eb))
def union(x):
    tot, cur, ce = 0, None, -1
    for c, s, e in sorted(x):
        if c != cur: cur, ce = c, -1
        if e > ce: tot += e - max(s, ce); ce = e
    return tot
log(f'{n} records, {nself} within one haplotype (left out), between haplotypes in species-file order {dict(ndir)}')
with open(f'{out}.hap_pairs.tsv', 'w') as o:
    print('hap1\thap2\tspecies1\tspecies2\trecords\taligned_bp\tsame_chrom_bp\tfrac_same_chrom\tcovered_bp_hap1\tcovered_bp_hap2', file=o)
    for (a, b) in sorted(rec, key=lambda k: (order[k[0]], order[k[1]])):
        k = (a, b)
        print(f'{a}\t{b}\t{sp[a]}\t{sp[b]}\t{rec[k]}\t{bp[k]}\t{same[k]}\t{same[k] / bp[k]:.4f}\t{union(iv[(k, a)])}\t{union(iv[(k, b)])}', file=o)
S = collections.defaultdict(lambda: [0, 0, 0, 0])
for (a, b), r in rec.items():
    s = S[(sp[a], sp[b])]; s[0] += r; s[1] += bp[(a, b)]; s[2] += same[(a, b)]; s[3] += 1
with open(f'{out}.species_pairs.tsv', 'w') as o:
    print('species1\tspecies2\thap_pairs\trecords\taligned_bp\tsame_chrom_bp\tfrac_same_chrom', file=o)
    for (x, y), s in S.items(): print(f'{x}\t{y}\t{s[3]}\t{s[0]}\t{s[1]}\t{s[2]}\t{s[2] / s[1]:.4f}', file=o)
with open(f'{out}.offchrom.tsv', 'w') as o:
    # also_same_chrom1/2: fraction of the seq1 (seq2) interval that the same haplotype pair also aligns to its own
    # chromosome: near 1 = an extra copy next to the homolog (repeat), near 0 = the only alignment of that region
    print('seq1\tstart1\tend1\tseq2\tstart2\tend2\tstrand\taligned_bp\tmatches\tmapq\talso_same_chrom1\talso_same_chrom2', file=o)
    def frac(x, c, s, e): return union([(c, max(s, s2), min(e, e2)) for c2, s2, e2 in x if c2 == c and s2 < e and e2 > s]) / (e - s)
    for r in sorted(off, key=lambda r: -r[7]):
        k, a, b = r[10:]
        print('\t'.join(map(str, r[:10])) + f'\t{frac(ivs[(k, a)], *r[0:3]):.3f}\t{frac(ivs[(k, b)], *r[3:6]):.3f}', file=o)
with open(f'{out}.offchrom_bins.tsv', 'w') as o:
    print('aligned_bp_bin\trecords\taligned_bp', file=o)
    for lab, (r, x) in zip(['<1kb', '1-5kb', '5-10kb', '>=10kb'], ob): print(f'{lab}\t{r}\t{x}', file=o)
kud = [h for h in sp if sp[h] == 'Saccharomyces kudriavzevii']; ref = 'S288C#0'
with open(f'{out}.kud_cover.tsv', 'w') as o:
    print('chrom\tlength\t' + '\t'.join(kud) + '\tany_kudriavzevii', file=o)
    for c in [c for c in L if hap(c) == ref]:
        per = [union([x for x in iv[(tuple(sorted((ref, h), key=order.get)), ref)] if x[0] == c]) for h in kud]
        anyk = union([x for h in kud for x in iv[(tuple(sorted((ref, h), key=order.get)), ref)] if x[0] == c])
        print(f'{c}\t{L[c]}\t' + '\t'.join(map(str, per)) + f'\t{anyk}', file=o)
log(f'{len(rec)} haplotype pairs, {len(S)} species pairs, {len(off)} off-chromosome records >= 10 kb')
