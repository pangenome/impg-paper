#!/usr/bin/env python3
"""Count copies of SGD R64 genes in FASTA sequences by approximate matching.

Usage: count_copies.py SGD_GFF.gz TARGET.fa GENE[,GENE...] MIN_IDENTITY OUT.tsv

For each gene (span of the GFF 'gene' feature, sequence from the GFF ##FASTA section):
1. seeds: 16-mers taken every 8 bp along the gene and its reverse complement, found exactly with str.find;
2. each seed hit opens a window of 1.3x the gene length on each side, windows on the same contig and strand
   are merged;
3. in each window Myers' bit-vector algorithm gives, for every window position, the smallest edit distance
   of the gene to a substring ending there; positions with edit distance <= (1 - MIN_IDENTITY) x length are
   grouped (gap > length/2 starts a new group) and the minimum of each group is one copy.
Identity = 1 - edit_distance / gene length. Output TSV: gene, length, contig, strand (orientation of the
R64 forward-strand gene span), end (0-based exclusive end of the match on the forward strand of the contig),
edit distance, identity.
"""
import gzip, sys, time

K, STEP = 16, 8

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

def read_fasta(lines):
    name, buf, out = None, [], {}
    for line in lines:
        line = line.rstrip('\n')
        if line.startswith('>'):
            if name is not None:
                out[name] = ''.join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line)
    if name is not None:
        out[name] = ''.join(buf).upper()
    return out

def revcomp(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))

def find_all(hay, needle):
    i = hay.find(needle)
    while i != -1:
        yield i
        i = hay.find(needle, i + 1)

def myers_scores(pattern, text):
    m = len(pattern)
    mask, high = (1 << m) - 1, 1 << (m - 1)
    peq = {c: 0 for c in 'ACGTN'}
    for i, c in enumerate(pattern):
        peq[c] |= 1 << i
    pv, mv, score, out = mask, 0, m, []
    for c in text:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = ((((eq & pv) + pv) & mask) ^ pv) | eq
        ph = (mv | (~(xh | pv) & mask)) & mask
        mh = pv & xh
        if ph & high:
            score += 1
        elif mh & high:
            score -= 1
        ph = (ph << 1) & mask
        mh = (mh << 1) & mask
        pv = (mh | (~(xv | ph) & mask)) & mask
        mv = ph & xv
        out.append(score)
    return out

gff, target, genes, min_id, out = sys.argv[1], sys.argv[2], sys.argv[3].split(','), float(sys.argv[4]), sys.argv[5]
log(f"inputs gff={gff} target={target} genes={genes} min_identity={min_id}")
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
        if len(f) >= 9 and f[2] == 'gene':
            attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
            for key in ('gene', 'Name'):
                if key in attrs:
                    feat[attrs[key]] = (f[0], int(f[3]), int(f[4]))
r64 = read_fasta(fasta_lines)
missing = [g for g in genes if g not in feat]
if missing:
    sys.exit(f"genes not in the SGD GFF: {missing}")
with open(target) as fh:
    tgt = read_fasta(fh)
log(f"read {len(tgt)} target sequences, {sum(map(len, tgt.values()))} bp")

with open(out, 'w') as o:
    o.write('gene\tlength\tcontig\tstrand\tend\tedit_distance\tidentity\n')
    for g in genes:
        chrom, s, e = feat[g]
        fwd = r64[chrom][s - 1:e]
        m, kmax = len(fwd), int((1 - min_id) * len(fwd))
        n_copies, n_windows = 0, 0
        for strand, q in (('+', fwd), ('-', revcomp(fwd))):
            seeds = {q[i:i + K] for i in range(0, m - K + 1, STEP)}
            for ctg, cs in tgt.items():
                pos = sorted({p for sd in seeds for p in find_all(cs, sd)})
                wins = []
                for p in pos:
                    a, b = max(0, p - int(1.3 * m)), min(len(cs), p + int(1.3 * m))
                    if wins and a <= wins[-1][1]:
                        wins[-1][1] = max(wins[-1][1], b)
                    else:
                        wins.append([a, b])
                n_windows += len(wins)
                hits = []
                for a, b in wins:
                    sc = myers_scores(q, cs[a:b])
                    for j, v in enumerate(sc):
                        if v <= kmax:
                            if hits and a + j + 1 - hits[-1][2] <= m // 2:
                                hits[-1][2] = a + j + 1
                                if v < hits[-1][1]:
                                    hits[-1][0], hits[-1][1] = a + j + 1, v
                            else:
                                hits.append([a + j + 1, v, a + j + 1])
                for end, ed, _ in hits:
                    n_copies += 1
                    o.write(f"{g}\t{m}\t{ctg}\t{strand}\t{end}\t{ed}\t{1 - ed / m:.5f}\n")
        log(f"{g} length {m}: {n_windows} seed windows, {n_copies} copies with identity >= {min_id}")
log("done")
