#!/usr/bin/env python3
"""Where do impg's gap pairs come from: the FastGA alignments or the smoothing? Usage:
gapsource.py CLS_IMPG.tsv HAPDIR SEQWISH_HAPDIR SEQWISH_COVDIR PAF REF_PATH SEQWISH_STRICT.vcf PHASES [SITES.tsv]
SITES.tsv (optional): one line per gap pair: POS, REF, ALT, size, haplotype, source.
For every impg-only indel of class 'not in minimap2: gap pair in this tool' (classify.py), and every carrier haplotype
of that class, we look for the same indel (same kind and size, within W bp):
  paf: in a FastGA alignment between REF_PATH and a contig of the haplotype (CIGAR I/D, impg align output = graph input);
  seqwish: in the haplotype's records of the gfa2vcf VCF of the graph before smoothing (--gfa-engine seqwish);
  seqwish_called: a record of SEQWISH_STRICT.vcf within W bp has a non-missing allele for the haplotype (PHASES as hapvcf.py);
  seqwish_aligned: the seqwish graph aligns the haplotype at this position (gfacov.py coverage).
Source of an indel (its best carrier, in this order): 'FastGA direct alignment' (paf), 'seqwish graph through other
alignments' (seqwish, not paf), 'smoothing: seqwish calls the haplotype here without this indel' (seqwish_called),
then, with no seqwish call but seqwish_aligned, whether a direct FastGA alignment covers the position (without this
indel) or not, and 'smoothing: haplotype not aligned before' (otherwise). Prints counts by source and size and writes nothing else."""
import sys, re, bisect, collections, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import size_bin
cls_tsv, H, SH, SC, paf, refp, swvcf, spec = sys.argv[1:9]; W = 10
CLASS = 'not in minimap2: gap pair in this tool'
kind = lambda r, a: 'ins' if len(a) > len(r) else 'del' if len(a) < len(r) else 'sub'
def recs(p):
    out = []
    if not os.path.exists(p): return out
    for l in open(p):
        if l[0] != '#':
            f = l.split('\t', 6); out.append((int(f[1]), f[3].upper(), f[4].upper()))
    return sorted(out)
def near(rs, pos, k, n):
    i = bisect.bisect_left(rs, (pos - W,))
    while i < len(rs) and rs[i][0] <= pos + W:
        q, r, a = rs[i]
        if kind(r, a) == k and abs(len(a) - len(r)) == n: return True
        i += 1
    return False
def bed(p): return sorted((int(a), int(b)) for _, a, b in (l.split() for l in open(p))) if os.path.exists(p) else []
def inbed(iv, p):
    i = bisect.bisect_right(iv, (p - 1, float('inf'))) - 1
    return i >= 0 and iv[i][0] <= p - 1 < iv[i][1]
# PAF indels of each haplotype relative to REF_PATH: (ref position of the anchor base, 1-based, kind, size)
pafind = collections.defaultdict(list); pafcov = collections.defaultdict(list)
for l in open(paf):
    f = l.rstrip('\n').split('\t')
    q, t = f[0], f[5]
    if refp not in (q, t) or q == t: continue
    other = t if q == refp else q; hap = '#'.join(other.split('#')[:2])
    cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))
    ref_is_t = t == refp
    # ref coordinate along the CIGAR: target forward; query forward on '+', backward on '-'
    pafcov[hap].append((int(f[7]), int(f[8])) if ref_is_t else (int(f[2]), int(f[3])))
    if ref_is_t: rpos, step = int(f[7]), 1
    elif f[4] == '+': rpos, step = int(f[2]), 1
    else: rpos, step = int(f[3]), -1
    for n, op in re.findall(r'(\d+)([=XIDM])', cg):
        n = int(n)
        ref_op = op in '=XMD' if ref_is_t else op in '=XMI'
        hap_ins = (op == 'I') if ref_is_t else (op == 'D')
        if op in 'ID':
            p = rpos if step == 1 else rpos - (0 if hap_ins else n)
            pafind[hap].append((p, 'ins' if hap_ins else 'del', n))
        if ref_op: rpos += step * n
for h in pafind: pafind[h].sort()
def paf_near(h, pos, k, n):
    rs = pafind.get(h, []); i = bisect.bisect_left(rs, (pos - W,))
    while i < len(rs) and rs[i][0] <= pos + W:
        if rs[i][1] == k and rs[i][2] == n: return True
        i += 1
    return False
haps = [l.strip() for l in open(f'{H}/haplotypes.txt')]
sw = {h: recs(f'{SH}/impg/{h}.vcf') for h in haps}; swcov = {h: bed(f'{SC}/{h}.bed') for h in haps}
phases = {x.split('=')[0]: x.split('=')[1].split(',') for x in spec.split(';') if x}
called = collections.defaultdict(list)  # haplotype: start positions of seqwish records with a non-missing allele
for l in open(swvcf):
    if l.startswith('##'): continue
    f = l.rstrip('\n').split('\t')
    if l[0] == '#': samples = f[9:]; continue
    for smp, g in zip(samples, f[9:]):
        al = g.split(':')[0].replace('/', '|').split('|'); hs = phases.get(smp, [f'{smp}#0'] * len(al))
        if al == ['.']: continue
        for h2, a in zip(hs, al):
            if a != '.': called[h2].append(int(f[1]))
for h2 in called: called[h2].sort()
def is_called(h, pos):
    c = called.get(h, []); i = bisect.bisect_left(c, pos - W)
    return i < len(c) and c[i] <= pos + W
SRC = ['FastGA direct alignment', 'seqwish graph through other alignments', 'smoothing: seqwish calls the haplotype here without this indel',
       'not in the direct FastGA alignment that covers it, no seqwish call', 'not in FastGA (no direct alignment here), no seqwish call',
       'smoothing: haplotype not aligned before']
paf_covers = lambda h, p: any(a <= p - 1 < b for a, b in pafcov.get(h, []))
cnt = collections.Counter(); ex = collections.defaultdict(list)
sites = open(sys.argv[9], 'w') if len(sys.argv) > 9 else None
for l in list(open(cls_tsv))[1:]:
    f = l.rstrip('\n').split('\t')
    if f[5] != CLASS: continue
    pos, r, a, n = int(f[0]), f[1], f[2], int(f[3]); k = kind(r, a); best = len(SRC) - 1
    for x in f[6].split(';'):
        h, c = x.split(':')
        if int(c) != 5: continue  # index of CLASS in classify.py RANK
        s = 0 if paf_near(h, pos, k, n) else 1 if near(sw[h], pos, k, n) else 2 if is_called(h, pos) else (3 if paf_covers(h, pos) else 4) if inbed(swcov[h], pos) else 5
        if s < best: best, bh = s, h
    cnt[(SRC[best], size_bin(n))] += 1; ex[SRC[best]].append((pos, r, a, n, bh))
    if len(sys.argv) > 9: print(pos, r, a, n, bh, SRC[best], sep='\t', file=sites)
bins = ['1', '2-5', '6-20', '21-50', '>50']
print('source\t' + '\t'.join(f'size_{b}' for b in bins) + '\ttotal')
for s in SRC:
    v = [cnt[(s, b)] for b in bins]; print(f'{s}\t' + '\t'.join(map(str, v)) + f'\t{sum(v)}')
print('total\t' + '\t'.join(str(sum(cnt[(s, b)] for s in SRC)) for b in bins) + f'\t{sum(cnt.values())}')
import random; random.seed(20261212)
for s in SRC:
    for e in random.sample(ex[s], min(3, len(ex[s]))): print(f'example\t{s}\t{e[4]}\tPOS {e[0]}\t{e[1][:20]}>{e[2][:20]}\t{e[3]} bp')
