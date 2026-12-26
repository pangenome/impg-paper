#!/usr/bin/env python3
# Place the 16 SGD R64 centromeres (GFF 'centromere' features CEN1-CEN16) on the reference haplotype by exact match of
# their sequence (cut from the ##FASTA section of the same GFF) or its reverse complement. Exits 1 unless every
# centromere has exactly one hit. Usage: place_cen.py SGD_GFF.gz ASSEMBLY.fa PREFIX [ID] > OUT.bed (0-based, half-open)
# ID: place this SGD feature instead of the centromeres
import gzip, re, sys
gff, fa, prefix = sys.argv[1:4]; ids = re.escape(sys.argv[4]) if len(sys.argv) > 4 else r'CEN\d+'
log = lambda m: print(f'place_cen: {m}', file=sys.stderr, flush=True)
def fasta(lines, keep=lambda n: True):
    out, name = {}, None
    for l in lines:
        if l.startswith('>'): name = l[1:].split()[0]; out[name] = [] if keep(name) else None
        elif name and out[name] is not None: out[name].append(l.strip().upper())
    return {k: ''.join(v) for k, v in out.items() if v is not None}
cen, fl, infa = {}, [], False
for l in gzip.open(gff, 'rt'):
    if infa: fl.append(l); continue
    if l.startswith('##FASTA'): infa = True; continue
    f = l.rstrip('\n').split('\t')
    m = len(f) > 8 and re.search(rf'(?:^|;)ID=({ids});', f[8])
    if m: cen[m.group(1)] = (f[0], int(f[3]), int(f[4]))
r64 = fasta(fl)
asm = fasta(open(fa), lambda n: n.startswith(prefix))
log(f'{len(cen)} features {ids} in {gff}, {len(asm)} contigs with prefix {prefix}')
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
bad = 0
for k, (c, s, e) in sorted(cen.items(), key=lambda x: (len(x[0]), x[0])):
    q = r64[c][s - 1:e]
    hits = [(n, m.start(), st) for n, seq in asm.items() for st, p in (('+', q), ('-', rc(q))) for m in re.finditer(f'(?={p})', seq)]
    log(f'{k} R64 {c}:{s}-{e} {len(q)} bp: {len(hits)} exact hits {hits}')
    if len(hits) != 1: bad += 1; continue
    n, a, st = hits[0]
    print(f'{n}\t{a}\t{a + len(q)}\t{k}\t0\t{st}')
if bad or not cen: sys.exit(f'place_cen: {bad} of {len(cen)} features without exactly one exact hit')
