#!/usr/bin/env python3
"""Place every nuclear SGD gene on the S288C#0 assembly (Yue et al. 2017), by exact match first, then by alignment.

Usage: place_all_genes.py SGD_GFF.gz ASSEMBLY.fa PREFIX MINIMAP2 THREADS OUT_PREFIX

Genes: GFF features of type 'gene' (SGD protein-coding ORFs: Verified, Uncharacterized, Dubious) not on chrmt. The gene
span is cut from the R64 chromosomes of the ##FASTA section of the same GFF, so coordinates and sequence share one release.
1. exact: every occurrence of the gene sequence or its reverse complement on the PREFIX contigs.
   Genes with one exact hit on the homologous contig (PREFIX + R64 chromosome name) are 'anchors'. For a gene with several
   hits, the expected position is the gene's R64 start plus the offset (assembly - R64) of the nearest anchor on the same
   chromosome; the hit on the homologous contig closest to it is kept, the number of hits is reported.
2. alignment: the remaining genes are aligned with minimap2 -x asm20 -c (secondary alignments kept) to the PREFIX contigs.
   The alignment on the homologous contig closest to the expected position is kept if it covers >= MIN_COV of the gene;
   identity = matching bases / alignment block length (PAF columns 10 and 11).
3. not placed: no exact hit and no such alignment; the reason is written (no alignment, only on another contig, or the
   best alignment covers too little of the gene).
Outputs: OUT_PREFIX.tsv (one row per gene) and OUT_PREFIX.bed (placed genes, 0-based half-open on the assembly).
"""
import bisect, collections, gzip, os, subprocess, sys, time
from urllib.parse import unquote

MIN_COV = 0.9

def log(m): print(f"[{time.strftime('%F %T %Z')}] place_all_genes: {m}", file=sys.stderr, flush=True)

def read_fasta(lines, keep=lambda n: True):
    out, name, buf = {}, None, []
    for l in lines:
        l = l.rstrip('\n')
        if l.startswith('>'):
            if name is not None and keep(name): out[name] = ''.join(buf).upper()
            name, buf = l[1:].split()[0], []
        else: buf.append(l)
    if name is not None and keep(name): out[name] = ''.join(buf).upper()
    return out

def revcomp(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))

def find_all(hay, needle):
    i = hay.find(needle)
    while i != -1:
        yield i
        i = hay.find(needle, i + 1)

gff, asm_fa, prefix, mm2, threads, out = sys.argv[1:7]
log(f'inputs gff={gff} assembly={asm_fa} prefix={prefix} minimap2={mm2} threads={threads} out={out} min_cov={MIN_COV}')
genes, fasta, in_fa = [], [], False
with gzip.open(gff, 'rt') as fh:
    for l in fh:
        if in_fa: fasta.append(l); continue
        if l.startswith('##FASTA'): in_fa = True; continue
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene' or f[0] == 'chrmt': continue
        a = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        genes.append({'sys': a['ID'], 'name': unquote(a.get('gene', a['ID'])), 'cls': a.get('orf_classification', 'NA'),
                      'chrom': f[0], 's': int(f[3]) - 1, 'e': int(f[4]), 'strand': f[6]})
r64 = read_fasta(fasta)
asm = read_fasta(open(asm_fa), keep=lambda n: n.startswith(prefix))
log(f'{len(genes)} nuclear gene features ({dict(collections.Counter(g["cls"] for g in genes))}), {len(r64)} R64 chromosomes, '
    f'{len(asm)} assembly contigs with prefix {prefix} ({sum(map(len, asm.values()))} bp)')
for g in genes:
    g['seq'] = r64[g['chrom']][g['s']:g['e']]; g['home'] = prefix + g['chrom']
    if g['home'] not in asm: raise SystemExit(f'{g["sys"]}: homologous contig {g["home"]} not in the assembly')
    g['hits'] = []
    for ctg, cs in asm.items():
        g['hits'] += [(ctg, i, i + len(g['seq']), '+') for i in find_all(cs, g['seq'])]
        g['hits'] += [(ctg, i, i + len(g['seq']), '-') for i in find_all(cs, revcomp(g['seq']))]
log(f'exact search done: {sum(1 for g in genes if g["hits"])} genes with >= 1 exact hit, '
    f'{sum(1 for g in genes if len(g["hits"]) > 1)} with > 1')
anchors = collections.defaultdict(list)   # chrom -> sorted (r64 start, offset)
for g in genes:
    if len(g['hits']) == 1 and g['hits'][0][0] == g['home'] and g['hits'][0][3] == '+':
        anchors[g['chrom']].append((g['s'], g['hits'][0][1] - g['s']))
for c in anchors: anchors[c].sort()
log(f'{sum(map(len, anchors.values()))} anchor genes (one exact hit, homologous contig, forward strand)')

def expected(g):
    a = anchors.get(g['chrom'], [])
    if not a: return None
    i = bisect.bisect_left(a, (g['s'],))
    near = min((x for x in (a[i - 1] if i > 0 else None, a[i] if i < len(a) else None) if x), key=lambda x: abs(x[0] - g['s']))
    return g['s'] + near[1]

# Genes with the same sequence (identical tandem copies such as ASP3-1..4) get distinct hits: gene-hit pairs on the
# homologous contig are taken in order of distance to the expected position, each hit and gene used once.
same = collections.defaultdict(list)
for g in genes:
    g['exp'] = expected(g)
    if any(h[0] == g['home'] for h in g['hits']): same[g['seq']].append(g)
    elif g['hits']:
        g['method'] = 'none'; g['why'] = f'exact hits only on other contigs: {",".join(sorted({h[0] for h in g["hits"]}))}'
for grp in same.values():
    pairs = sorted((abs(h[1] - g['exp']) if g['exp'] is not None else 0, i, h) for i, g in enumerate(grp) for h in g['hits'] if h[0] == g['home'])
    used = set()
    for d, i, h in pairs:
        if 'place' in grp[i] or h in used: continue
        grp[i]['place'] = (*h, 1.0, 1.0); grp[i]['method'] = 'exact'; grp[i]['why'] = '-'; used.add(h)
    for g in grp:   # more genes than copies on the homologous contig: share the closest copy
        if 'place' not in g:
            h = min((h for h in g['hits'] if h[0] == g['home']), key=lambda h: abs(h[1] - g['exp']) if g['exp'] is not None else 0)
            g['place'] = (*h, 1.0, 1.0); g['method'] = 'exact'; g['why'] = '-'
            log(f'{g["sys"]} {g["name"]}: more identical genes than copies on {g["home"]}, shares the copy at {h[1]}')
    if len(grp) > 1: log('identical genes ' + ', '.join(f'{g["name"]}->{g["place"][1]}' for g in grp))
rest = [g for g in genes if not g['hits']]
log(f'{len(rest)} genes without an exact hit go to minimap2')
fa_in, paf_out = f'{out}.unplaced.fa', f'{out}.unplaced.paf'
with open(fa_in, 'w') as o:
    for g in rest: o.write(f'>{g["sys"]}\n{g["seq"]}\n')
ref = f'{out}.ref.fa'
with open(ref, 'w') as o:
    for ctg, cs in asm.items(): o.write(f'>{ctg}\n{cs}\n')
cmd = [mm2, '-x', 'asm20', '-c', '--secondary=yes', '-N', '50', '-t', threads, '-o', paf_out, ref, fa_in]
log('run ' + ' '.join(cmd))
subprocess.run(cmd, check=True)
os.remove(ref)
aln = collections.defaultdict(list)
for l in open(paf_out):
    x = l.split('\t')
    aln[x[0]].append((x[5], int(x[7]), int(x[8]), x[4], int(x[9]) / int(x[10]), (int(x[3]) - int(x[2])) / int(x[1])))
for g in rest:
    a = aln.get(g['sys'], [])
    home = [h for h in a if h[0] == g['home'] and h[5] >= MIN_COV]
    if home:
        best = min(home, key=lambda h: abs(h[1] - g['exp']) if g['exp'] is not None else -h[4])
        g['place'] = best; g['method'] = 'minimap2'; g['why'] = '-'
    else:
        g['method'] = 'none'
        if not a: g['why'] = 'no minimap2 alignment'
        elif not any(h[0] == g['home'] for h in a): g['why'] = f'alignments only on other contigs: {",".join(sorted({h[0] for h in a}))}'
        else: g['why'] = f'best query coverage on {g["home"]} {max(h[5] for h in a if h[0] == g["home"]):.3f} < {MIN_COV}'
        if g['exp'] is not None:
            w = asm[g['home']][max(0, g['exp']):g['exp'] + len(g['seq'])]
            g['why'] += f'; expected interval {g["home"]}:{g["exp"]}-{g["exp"] + len(g["seq"])} is {w.count("N") / max(1, len(w)):.2f} N'
with open(f'{out}.tsv', 'w') as o, open(f'{out}.bed', 'w') as b:
    o.write('systematic\tgene\tclass\tr64\tlength\tmethod\tn_exact_hits\tcontig\tstart\tend\tstrand\tidentity\tquery_cov\tdist_to_expected\treason\n')
    for g in genes:
        r = f'{g["chrom"]}:{g["s"] + 1}-{g["e"]}({g["strand"]})'
        if g['method'] == 'none':
            o.write(f'{g["sys"]}\t{g["name"]}\t{g["cls"]}\t{r}\t{len(g["seq"])}\tnone\t{len(g["hits"])}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t{g["why"]}\n'); continue
        c, s, e, st, ident, cov = g['place']
        d = 'NA' if g['exp'] is None else s - g['exp']
        o.write(f'{g["sys"]}\t{g["name"]}\t{g["cls"]}\t{r}\t{len(g["seq"])}\t{g["method"]}\t{len(g["hits"])}\t{c}\t{s}\t{e}\t{st}\t{ident:.5f}\t{cov:.3f}\t{d}\t-\n')
        b.write(f'{c}\t{s}\t{e}\t{g["name"]}\t{g["sys"]}\t{g["cls"]}\n')
n = collections.Counter(g['method'] for g in genes)
log(f'placed: exact {n["exact"]}, minimap2 {n["minimap2"]}, not placed {n["none"]} of {len(genes)}')
for g in genes:
    if g['method'] == 'none': log(f'not placed {g["sys"]} {g["name"]} {g["cls"]} {g["chrom"]}:{g["s"] + 1}-{g["e"]} {len(g["seq"])} bp: {g["why"]}')
