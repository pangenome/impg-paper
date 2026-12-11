#!/usr/bin/env python3
"""Place SGD R64 genes on an assembly by sequence.

Usage: place_genes.py SGD_GFF.gz ASSEMBLY.fa SAMPLE_PREFIX GENE[,GENE...] OUT.tsv

The gene span (GFF 'gene' feature) is cut from the chromosome sequences in the ##FASTA section of the
same GFF, so coordinates and sequence come from one SGD release. Placement on the assembly:
1. exact match: every occurrence of the gene sequence or its reverse complement;
2. if there is no exact match: anchor alignment. Every exact hit of the first 40 bp of the gene is paired
   with an exact hit of the last 40 bp on the same contig and strand at a distance between 0.8x and 1.2x
   the gene length; the gene is aligned end to end (global edit distance) to each anchored segment, and
   identity = 1 - edit_distance / max(gene length, segment length). Segments with identity >= 0.90 are kept.
Output TSV, 0-based half-open coordinates on the assembly; strand is the orientation of the R64 forward-strand
gene span on the assembly contig. Exits non-zero if a gene has no placement.
"""
import gzip, sys, time

ANCHOR, MIN_ID = 40, 0.90

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

def read_fasta(lines, keep=None):
    name, buf, out = None, [], {}
    for line in lines:
        line = line.rstrip('\n')
        if line.startswith('>'):
            if name is not None and (keep is None or keep(name)):
                out[name] = ''.join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line)
    if name is not None and (keep is None or keep(name)):
        out[name] = ''.join(buf).upper()
    return out

def revcomp(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))

def find_all(hay, needle):
    i = hay.find(needle)
    while i != -1:
        yield i
        i = hay.find(needle, i + 1)

def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[-1]

gff, asm_fa, prefix, genes, out = sys.argv[1:6]
genes = genes.split(',')
log(f"inputs gff={gff} assembly={asm_fa} prefix={prefix} genes={genes}")

feat, fasta_lines, in_fasta = {}, [], False
with gzip.open(gff, 'rt') as fh:
    for line in fh:
        if in_fasta:
            fasta_lines.append(line)
            continue
        if line.startswith('##FASTA'):
            in_fasta = True
            continue
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene':
            continue
        attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        for key in ('gene', 'Name'):
            if key in attrs:
                feat[attrs[key]] = (attrs['Name'], f[0], int(f[3]), int(f[4]), f[6])
r64 = read_fasta(fasta_lines)
log(f"read {len(feat)} gene names and {len(r64)} R64 chromosomes from the GFF")
missing = [g for g in genes if g not in feat]
if missing:
    sys.exit(f"genes not in the SGD GFF: {missing}")

with open(asm_fa) as fh:
    asm = read_fasta(fh, keep=lambda n: n.startswith(prefix))
log(f"read {len(asm)} contigs with prefix {prefix}, {sum(map(len, asm.values()))} bp")

n_unplaced = 0
with open(out, 'w') as o:
    o.write('gene\tsystematic\tr64\tlength\tmethod\tn_hits\tcontig\tstart\tend\tstrand\tidentity\n')
    for g in genes:
        sysn, chrom, s, e, strand = feat[g]
        seq = r64[chrom][s - 1:e]
        r = f"{chrom}:{s}-{e}({strand})"
        hits, method = [], 'exact'
        for ctg, cs in asm.items():
            hits += [(ctg, i, i + len(seq), '+', 1.0) for i in find_all(cs, seq)]
            hits += [(ctg, i, i + len(seq), '-', 1.0) for i in find_all(cs, revcomp(seq))]
        if not hits:
            method, n_pairs = 'anchor+editdistance', 0
            for ctg, cs in asm.items():
                for st, q in (('+', seq), ('-', revcomp(seq))):
                    ends = list(find_all(cs, q[-ANCHOR:]))
                    for a in find_all(cs, q[:ANCHOR]):
                        for b in ends:
                            seg_len = b + ANCHOR - a
                            if 0.8 * len(q) <= seg_len <= 1.2 * len(q):
                                n_pairs += 1
                                ed = edit_distance(q, cs[a:a + seg_len])
                                ident = 1 - ed / max(len(q), seg_len)
                                log(f"{g} anchored segment {ctg}:{a}-{a + seg_len}({st}) edit distance {ed} identity {ident:.5f}")
                                if ident >= MIN_ID:
                                    hits.append((ctg, a, a + seg_len, st, ident))
            log(f"{g}: {n_pairs} anchored segments, {len(hits)} with identity >= {MIN_ID}")
        log(f"{g} {sysn} R64 {r} length {len(seq)}: {len(hits)} {method} hits")
        if not hits:
            n_unplaced += 1
            o.write(f"{g}\t{sysn}\t{r}\t{len(seq)}\tnone\t0\tNA\tNA\tNA\tNA\tNA\n")
        for ctg, a, b, st, ident in sorted(hits):
            o.write(f"{g}\t{sysn}\t{r}\t{len(seq)}\t{method}\t{len(hits)}\t{ctg}\t{a}\t{b}\t{st}\t{ident:.5f}\n")
log(f"done, {n_unplaced} genes without a placement")
if n_unplaced:
    sys.exit(f"{n_unplaced} genes have no placement on {prefix}")
