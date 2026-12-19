#!/usr/bin/env python3
"""Inversion truth set from SyRI, one chromosome per haplotype.
scaffold PAF CONTIGS.fa OUT.fa OUT.map: order and orient the contigs of a fragmented haplotype on the reference (minimap2 PAF of
  contigs vs reference; strand = strand with most aligned bp, position = reference start of the longest record on that strand),
  join them with 100 N into one sequence named chrV, write contig offset, length and strand.
collect MAPDIR SYRIDIR LABEL: SyRI INV, INVTR and INVDP rows of every <A>__<B>syri.out mapped back to the input sequence names and
  coordinates (0-based, half open), one row per call, both sides; a call crossing a scaffold gap is cut to the contig of its midpoint."""
import sys, os, glob
def fasta(f):
    n, s = None, []
    for l in open(f):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s)
def rc(s): return s[::-1].translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))
if sys.argv[1] == 'scaffold':
    paf, fa, ofa, omap = sys.argv[2:6]; best = {}; bp = {}
    for l in open(paf):
        a = l.split('\t'); q, s, ln, ts = a[0], a[4], int(a[3]) - int(a[2]), int(a[7])
        bp[(q, s)] = bp.get((q, s), 0) + ln
        if ln > best.get((q, s), (0, 0))[0]: best[(q, s)] = (ln, ts)
    seqs = dict(fasta(fa)); rows = []
    for c in seqs:
        if (c, '+') not in bp and (c, '-') not in bp: sys.exit(f'scaffold: contig {c} has no alignment to the reference')
        s = '+' if bp.get((c, '+'), 0) >= bp.get((c, '-'), 0) else '-'
        rows.append((best[(c, s)][1], c, s))
    rows.sort(); out, m, off = [], [], 0
    for ts, c, s in rows:
        if out: out.append('N' * 100); off += 100
        out.append(seqs[c] if s == '+' else rc(seqs[c])); m.append(f'{c}\t{off}\t{len(seqs[c])}\t{s}\t{ts}'); off += len(seqs[c])
    open(ofa, 'w').write('>chrV\n' + ''.join(out) + '\n'); open(omap, 'w').write('\n'.join(m) + '\n')
    print(f'scaffold {fa}: {len(rows)} contigs, {off} bp, order ' + ' '.join(f'{c}{s}' for _, c, s in rows), file=sys.stderr)
elif sys.argv[1] == 'collect':
    mapdir, syridir, lab = sys.argv[2:5]
    def load(h):  # haplotype -> list of (contig, offset, len, strand); unfragmented: one row with its own name
        f = f'{mapdir}/{h}.map'
        return [(a[0], int(a[1]), int(a[2]), a[3]) for a in (l.split('\t') for l in open(f))]
    def back(h, s, e):  # 1-based inclusive SyRI coordinates on the pseudo-chromosome -> input sequence, 0-based half open
        s, e = min(s, e), max(s, e); s0, m = s - 1, (s - 1 + e) / 2
        for c, off, ln, st in load(h):
            if off <= m < off + ln:
                a, b = max(s0, off) - off, min(e, off + ln) - off
                return (c, a, b, int(b - a < e - s0)) if st == '+' else (c, ln - b, ln - a, int(b - a < e - s0))
        return None
    print('id\ttype\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\tlen_a\tlen_b\tcut')
    n = gap = 0
    for f in sorted(glob.glob(f'{syridir}/*__*syri.out')):
        ha, hb = os.path.basename(f)[:-len('syri.out')].split('__')
        for l in open(f):
            a = l.rstrip('\n').split('\t')
            if a[10] not in ('INV', 'INVTR', 'INVDP'): continue
            ra, rb = back(ha, int(a[1]), int(a[2])), back(hb, int(a[6]), int(a[7]))
            if not ra or not rb: gap += 1; print(f'collect: {ha}__{hb} {a[8]} midpoint in a scaffold gap, dropped', file=sys.stderr); continue
            n += 1
            print(f'{lab}:{ha}__{hb}:{a[8]}\t{a[10]}\t{ra[0]}\t{ra[1]}\t{ra[2]}\t{rb[0]}\t{rb[1]}\t{rb[2]}\t{ra[2] - ra[1]}\t{rb[2] - rb[1]}\t{ra[3] | rb[3]}')
    print(f'collect {lab}: {n} calls, {gap} dropped (midpoint in a gap)', file=sys.stderr)
