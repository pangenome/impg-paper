#!/usr/bin/env python3
"""Curated list of complex S. cerevisiae genes for genotyping, with a written reason per gene.

Usage: complex_genes.py SGD_GFF.gz GENES_TSV CONTIG_FAI YGOB_PILLARS OUT.tsv   (python with edlib)

Categories (a gene can have several; all are listed in the reason):
- cnv_tandem: copy-number-variable or tandem families named in the task: CUP1-1/2, ENA1/2/5, ASP3-1..4, every HXT gene,
  the MAL loci (MAL1x, MAL3x).
- subtelomeric: FLO (FLO1, FLO5, FLO9, FLO10, FLO11), SUC2, MAL1x/MAL3x, PAU (seripauperins), COS1-COS12, YRF1-*.
- ty_nearby: Verified or Uncharacterized genes whose span is within TY_DIST bp of a full-length Ty element (GFF feature
  LTR_retrotransposon, R64 coordinates).
- wgd_pair: both genes of a YGOB ohnolog pair (Byrne and Wolfe, Pillars.tab v7-Aug2012, S. cerevisiae columns 12 and 22)
  whose gene spans have nucleotide identity >= WGD_ID (1 - edlib global edit distance / longer length).
Every reason gives the gene's distance to the nearest end of its S288C#0 contig.
"""
import gzip, re, sys, time
from urllib.parse import unquote
import edlib

TY_DIST, WGD_ID = 1000, 0.80   # 0.90 keeps 1 of 545 YGOB pairs (99th percentile 0.852)

def log(m): print(f"[{time.strftime('%F %T %Z')}] complex_genes: {m}", file=sys.stderr, flush=True)

gff, genes_tsv, fai, pillars, out = sys.argv[1:6]
log(f'inputs {gff} {genes_tsv} {fai} {pillars}; TY_DIST {TY_DIST} WGD_ID {WGD_ID}')
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
hdr = open(genes_tsv).readline().rstrip('\n').split('\t')
genes = [dict(zip(hdr, l.rstrip('\n').split('\t'))) for l in list(open(genes_tsv))[1:]]
bysys = {g['systematic']: g for g in genes}
ty, fasta, in_fa = [], [], False
with gzip.open(gff, 'rt') as fh:
    for l in fh:
        if in_fa: fasta.append(l.rstrip('\n')); continue
        if l.startswith('##FASTA'): in_fa = True; continue
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) >= 9 and f[2] == 'LTR_retrotransposon':
            ty.append((f[0], int(f[3]) - 1, int(f[4]), unquote(dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)['ID'])))
r64, name = {}, None
for l in fasta:
    if l.startswith('>'): name = l[1:].split()[0]; r64[name] = []
    else: r64[name].append(l)
r64 = {k: ''.join(v).upper() for k, v in r64.items()}
log(f'{len(genes)} genes, {len(ty)} full-length Ty elements (LTR_retrotransposon), {len(r64)} R64 chromosomes')

def r64iv(g):
    m = re.match(r'(\w+):(\d+)-(\d+)\(([+-])\)', g['r64']); return m.group(1), int(m.group(2)) - 1, int(m.group(3))
def endkb(g):
    if g['method'] == 'none': return 'not placed on S288C#0'
    c, s, e = g['contig'], int(g['start']), int(g['end'])
    return f'{min(s, clen[c] - e) / 1000:.1f} kb from the nearest end of {c}'

why = {}
def add(g, text): why.setdefault(g['systematic'], []).append(text)
fam = [(r'^CUP1-[12]$', 'cnv_tandem', 'CUP1 tandem metallothionein array, copy number varies between strains'),
       (r'^ENA[125]$', 'cnv_tandem', 'ENA1/ENA2/ENA5 tandem Na+-ATPase array'),
       (r'^ASP3-[1-4]$', 'cnv_tandem', 'ASP3 tandem asparaginase cluster'),
       (r'^HXT\d+$', 'cnv_tandem', 'HXT hexose transporter family'),
       (r'^MAL[13][123]$', 'cnv_tandem', 'MAL locus (maltose utilisation), variable number of loci between strains'),
       (r'^MAL[13][123]$', 'subtelomeric', 'MAL loci are subtelomeric'),
       (r'^FLO(1|5|9|10|11)$', 'subtelomeric', 'FLO flocculin family'),
       (r'^SUC2$', 'subtelomeric', 'SUC invertase family (S288C carries only SUC2)'),
       (r'^PAU\d+$', 'subtelomeric', 'PAU seripauperin family'),
       (r'^COS([1-9]|1[0-2])$', 'subtelomeric', 'COS family'),
       (r'^YRF1-\d+$', 'subtelomeric', "YRF1 helicase of the Y' element")]
for g in genes:
    for rx, cat, text in fam:
        if re.match(rx, g['gene']): add(g, f'{cat}: {text}')
log(f'{len(why)} genes from the named families')
n0 = len(why)
for g in genes:
    if g['class'] not in ('Verified', 'Uncharacterized'): continue
    c, s, e = r64iv(g)
    near = [(max(0, t[1] - e, s - t[2]), t[3]) for t in ty if t[0] == c and max(0, t[1] - e, s - t[2]) <= TY_DIST]
    if near:
        d, tid = min(near); add(g, f'ty_nearby: {tid} at {d} bp (R64)')
log(f'ty_nearby adds {len(why) - n0} genes not already listed ({sum(1 for v in why.values() if any(x.startswith("ty_nearby") for x in v))} genes with a Ty within {TY_DIST} bp)')
pairs = []
for l in open(pillars):
    f = l.rstrip('\n').split('\t')
    if f[11].startswith('Y') and f[21].startswith('Y'): pairs.append((f[11], f[21]))
log(f'{len(pairs)} YGOB ohnolog pairs')
n1, ids = len(why), []
for a, b in pairs:
    if a not in bysys or b not in bysys: log(f'ohnolog pair {a} {b}: not both in the SGD gene features, skipped'); continue
    sa, sb = (r64[c][s:e] for c, s, e in (r64iv(bysys[a]), r64iv(bysys[b])))
    sa =sa if bysys[a]['r64'][-2] == '+' else sa[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    sb = sb if bysys[b]['r64'][-2] == '+' else sb[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    ident = 1 - edlib.align(sa, sb, mode='NW')['editDistance'] / max(len(sa), len(sb))
    ids.append(ident)
    if ident >= WGD_ID:
        for x, y in ((a, b), (b, a)): add(bysys[x], f'wgd_pair: ohnolog {bysys[y]["gene"]} ({y}), nucleotide identity {ident:.4f}')
ids.sort()
log(f'ohnolog identity quantiles 50/90/95/99%: {ids[len(ids) // 2]:.3f}/{ids[int(len(ids) * 0.9)]:.3f}/{ids[int(len(ids) * 0.95)]:.3f}/{ids[int(len(ids) * 0.99)]:.3f}; '
    f'pairs >= {WGD_ID}: {sum(1 for x in ids if x >= WGD_ID)}; wgd_pair adds {len(why) - n1} genes')
with open(out, 'w') as o:
    o.write('gene\tsystematic\tcategory\treason\n')
    for g in genes:
        if g['systematic'] not in why: continue
        v = why[g['systematic']]
        o.write(f'{g["gene"]}\t{g["systematic"]}\t{",".join(sorted({x.split(":")[0] for x in v}))}\t{"; ".join(v)}; {endkb(g)}\n')
log(f'{len(why)} complex genes written to {out}')
