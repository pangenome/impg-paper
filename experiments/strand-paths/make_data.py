#!/usr/bin/env python3
"""Synthetic inversion data for the reverse-strand path check. Usage: make_data.py OUTDIR
A: 6,000 random bp. B: A[0:3000] then the reverse complement of A[3000:6000], each with its own SNPs (B carries an inversion).
C: A with other SNPs. aln.paf aligns B and C to A with exact = / X CIGARs, so a query of A:0-6000 returns
B:0-3000 on + and B:3000-6000 on -, two adjacent intervals of one sequence on opposite strands.
pieces.fa holds B:0-3000 and B:3000-6000 as two records (for `impg graph`, which reads records, not intervals)."""
import random, sys, os
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
rng = random.Random(7)
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
A = ''.join(rng.choice('ACGT') for _ in range(6000))
def mutate(s, every):
    s = list(s)
    for i in range(every // 2, len(s), every):
        s[i] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[i]]
    return ''.join(s)
Bfwd = mutate(A, 97)                      # B's bases in A's orientation
B = Bfwd[:3000] + rc(Bfwd[3000:])
C = mutate(A, 131)
def cigar(t, q):                          # t and q in the same orientation, same length
    ops, last, n = [], None, 0
    for a, b in zip(t, q):
        op = '=' if a == b else 'X'
        if op == last: n += 1
        else:
            if last: ops.append(f'{n}{last}')
            last, n = op, 1
    ops.append(f'{n}{last}')
    return ''.join(ops)
def paf(qn, ql, qs, qe, strand, tn, tl, ts, te, tseq, qseq_in_t):
    m = sum(a == b for a, b in zip(tseq, qseq_in_t))
    return f'{qn}\t{ql}\t{qs}\t{qe}\t{strand}\t{tn}\t{tl}\t{ts}\t{te}\t{m}\t{te - ts}\t60\tcg:Z:{cigar(tseq, qseq_in_t)}\n'
with open(f'{out}/seqs.fa', 'w') as f:
    for n, s in (('A', A), ('B', B), ('C', C)): f.write(f'>{n}\n{s}\n')
with open(f'{out}/pieces.fa', 'w') as f:
    f.write(f'>A\n{A}\n>B:0-3000\n{B[:3000]}\n>B:3000-6000\n{B[3000:]}\n>C\n{C}\n')
with open(f'{out}/aln.paf', 'w') as f:
    f.write(paf('B', 6000, 0, 3000, '+', 'A', 6000, 0, 3000, A[:3000], B[:3000]))
    f.write(paf('B', 6000, 3000, 6000, '-', 'A', 6000, 3000, 6000, A[3000:], rc(B[3000:])))
    f.write(paf('C', 6000, 0, 6000, '+', 'A', 6000, 0, 6000, A, C))
print(f'wrote {out}/seqs.fa, pieces.fa, aln.paf', file=sys.stderr)
