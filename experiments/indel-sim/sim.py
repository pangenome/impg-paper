#!/usr/bin/env python3
"""Simulate haplotypes of one reference chromosome with known SNVs and indels, on a tree, and write the truth per haplotype.
Usage: sim.py REF.fa REF_NAME SEED OUTDIR
Tree (BRANCHES): each branch adds events at a rate (events per reference bp) to its parent's events; a leaf haplotype
carries the events of its whole lineage. Events are placed in reference coordinates and never overlap or touch (each keeps
1 free reference base on both sides, so every truth record is separate), except the SNVs of one cluster, which sit 2-4 bp
apart (one free base between them). Event mix per branch: INDEL_FRAC indels, the rest SNVs, of which CLUSTER_FRAC sit in
clusters of 2-4 SNVs spanning at most 10 bp. SNV: one of the 3 other bases, uniform. Indel: insertion or deletion with
probability 1/2, size k in 1..50 with P(k) proportional to k^-1.8, inserted bases uniform random.
Writes OUTDIR/haps.fa (reference + leaves, PanSN names LEAF#0#REF_CHR), OUTDIR/truth/LEAF.vcf (anchored VCF, GT 1),
and prints per leaf: SNVs, SNVs in clusters, insertions, deletions, indel bp, events per reference bp, length."""
import sys, os, random, bisect, collections
ref_fa, ref_name, seed, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
INDEL_FRAC, CLUSTER_FRAC, MAXLEN, ALPHA, EDGE = 0.10, 0.30, 50, 1.8, 100
# name, parent ('' = reference), events per bp on this branch; leaves are the names nobody has as parent
BRANCHES = [('cerA', '', 0.003)] + [(f'cer{i}', 'cerA', 0.002) for i in range(1, 7)] + \
           [('midA', '', 0.025)] + [(f'mid{i}', 'midA', 0.005) for i in range(1, 3)] + \
           [('parA', '', 0.105)] + [(f'par{i}', 'parA', 0.005) for i in range(1, 4)]
seq = ''.join(l.strip() for l in open(ref_fa) if not l.startswith('>')).upper()
L = len(seq); rng = random.Random(seed)
sizes = list(range(1, MAXLEN + 1)); weights = [k ** -ALPHA for k in sizes]
print(f'reference {ref_name} {L} bp, seed {seed}, INDEL_FRAC {INDEL_FRAC}, CLUSTER_FRAC {CLUSTER_FRAC}, sizes 1-{MAXLEN} ~ k^-{ALPHA}', file=sys.stderr)
class Occ:  # occupied reference positions (0-based, half-open blocks kept sorted)
    def __init__(self, blocks=()): self.b = sorted(blocks)
    def free(self, a, e):
        i = bisect.bisect_left(self.b, (e,))
        return not (i > 0 and self.b[i - 1][1] > a)
    def add(self, a, e): bisect.insort(self.b, (a, e))
def snv(p): return (p, seq[p], rng.choice([b for b in 'ACGT' if b != seq[p]]))
def place(occ, n_target):  # events as (0-based ref pos of first REF base, REF, ALT); indels anchored on the base before
    ev, n, tries = [], 0, 0
    n_snv = n_target - round(n_target * INDEL_FRAC); n_clu = round(n_snv * CLUSTER_FRAC); s_clu = s_one = n_ind = 0
    while n < n_target:
        tries += 1
        if tries > 50 * n_target: sys.exit(f'cannot place {n_target} events, placed {n}')
        p = rng.randrange(EDGE, L - EDGE - MAXLEN)
        if n_ind < n_target - n_snv:
            k = rng.choices(sizes, weights)[0]
            if rng.random() < 0.5:  # deletion of seq[p+1 .. p+k], anchor p
                if not occ.free(p - 1, p + k + 2): continue
                e = (p, seq[p:p + k + 1], seq[p]); occ.add(p - 1, p + k + 2)
            else:
                if not occ.free(p - 1, p + 2): continue
                e = (p, seq[p], seq[p] + ''.join(rng.choice('ACGT') for _ in range(k))); occ.add(p - 1, p + 2)
            ev.append(e); n_ind += 1; n += 1
        elif s_clu < n_clu:
            m = min(rng.randint(2, 4), n_clu - s_clu)
            if m < 2: s_clu = n_clu; continue
            ps = [p]
            for _ in range(m - 1): ps.append(ps[-1] + rng.randint(2, 4))
            if ps[-1] - ps[0] >= 10 or not occ.free(ps[0] - 1, ps[-1] + 2): continue
            occ.add(ps[0] - 1, ps[-1] + 2); ev += [snv(q) for q in ps]; s_clu += m; n += m
        else:
            if not occ.free(p - 1, p + 2): continue
            occ.add(p - 1, p + 2); ev.append(snv(p)); s_one += 1; n += 1
    return ev
events = {'': []}; blocks = {'': []}
for name, par, rate in BRANCHES:
    occ = Occ(blocks[par]); own = place(occ, round(rate * L))
    events[name] = sorted(events[par] + own); blocks[name] = occ.b
    print(f'branch {name} (parent {par or "reference"}): {len(own)} events, rate {rate}', file=sys.stderr)
leaves = [n for n, _, _ in BRANCHES if n not in {p for _, p, _ in BRANCHES}]
os.makedirs(f'{out}/truth', exist_ok=True)
fa = open(f'{out}/haps.fa', 'w')
def wfa(name, s): fa.write(f'>{name}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')
wfa(ref_name, seq)
chrom = ref_name.split('#')[-1]
print('haplotype\tsnv\tsnv_in_cluster\tins\tdel\tindel_bp\tevents_per_bp\tlength')
clu = lambda ev: {e for i, e in enumerate(ev) if len(e[1]) == len(e[2]) == 1 and any(
    len(f[1]) == len(f[2]) == 1 and 0 < abs(f[0] - e[0]) <= 4 for f in ev[max(0, i - 3):i + 4])}
for h in leaves:
    ev, parts, last = events[h], [], 0
    for p, r, a in ev:
        if seq[p:p + len(r)] != r: sys.exit(f'{h}: REF mismatch at {p}')
        parts.append(seq[last:p]); parts.append(a); last = p + len(r)
    parts.append(seq[last:]); hs = ''.join(parts)
    wfa(f'{h}#0#{chrom}', hs)
    with open(f'{out}/truth/{h}.vcf', 'w') as o:
        o.write(f'##fileformat=VCFv4.2\n##contig=<ID={ref_name},length={L}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        o.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{h}#0\n')
        for p, r, a in ev: o.write(f'{ref_name}\t{p + 1}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t1\n')
    c = collections.Counter('snv' if len(r) == len(a) else 'ins' if len(a) > len(r) else 'del' for _, r, a in ev)
    print(f'{h}\t{c["snv"]}\t{len(clu(ev))}\t{c["ins"]}\t{c["del"]}\t{sum(abs(len(a) - len(r)) for _, r, a in ev)}\t{len(ev) / L:.4f}\t{len(hs)}')
