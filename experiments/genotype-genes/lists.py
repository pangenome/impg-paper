#!/usr/bin/env python3
"""Three published gene sets as subsets of the 1,053 all-gene regions (coordinator and user, 2026-12-12).
Rule, fixed before scoring: a region of regions/all.refined.bed belongs to a subset when at least one listed gene,
placed on S288C#0 by place_all_genes.py, overlaps it by at least 1 bp. No region is added or changed.
Lists, used exactly as published (lists/raw, sources and md5 in lists/sources.tsv):
  ygob_v1   Byrne and Wolfe 2005: YGOB v1 Pillars.tab, rows with both S. cerevisiae slots filled (columns 3 and 8).
  peter2018 Peter et al. 2018 Table S3: ORFs with "Precence in S288c" = S288c; the systematic name follows the
            pangenome ID in "Annotation Name"; a family representative (_NumOfGenes_N) is taken by its own name.
  yue2017   Yue et al. 2017 subtelomeres (SGDref.subtelomere.gff, R64-1-1): SGD nuclear genes whose R64 interval lies
            inside a subtelomere.
Usage: lists.py PETER_TABLE_S3.xlsx GENES.S288C.tsv ALL.refined.bed OUTDIR
(PETER xlsx: soffice --headless --convert-to xlsx lists/raw/peter2018_MOESM3_ESM.xls, as xlrd is not installed)"""
import csv, os, sys, openpyxl
xlsx, genes_p, bed_p, out = sys.argv[1:5]; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lists', 'raw')
def log(m): print(f'lists: {m}', file=sys.stderr, flush=True)
G = list(csv.DictReader(open(genes_p), delimiter='\t'))
by = {}
for g in G: by[g['systematic'].upper()] = g; by.setdefault(g['gene'].upper(), g)
L = {}
L['ygob_v1'] = sorted({x for l in open(f'{R}/ygob_v1_Pillars.tab') for f in [l.rstrip('\n').split('\t')] if f[2] != '---' and f[7] != '---' for x in (f[2], f[7])})
rows = list(openpyxl.load_workbook(xlsx, read_only=True)['Table S3'].iter_rows(values_only=True))
h = rows[2]; ia, ip = h.index('Annotation Name'), h.index('Precence in S288c')
L['peter2018'] = [str(r[ia]).split('-', 1)[1].split('_NumOfGenes_')[0] for r in rows[3:] if r and r[ia] and r[ip] == 'S288c']
sub = [(f[0], int(f[3]) - 1, int(f[4])) for f in (l.split('\t') for l in open(f'{R}/yue2017_SGDref.subtelomere.gff') if not l.startswith('#'))]
def r64(g): c, x = g['r64'].split(':'); s, e = x.split('(')[0].split('-'); return c, int(s) - 1, int(e)
L['yue2017'] = [g['systematic'] for g in G if any(c == r64(g)[0] and s <= r64(g)[1] and r64(g)[2] <= e for c, s, e in sub)]
bed = [l.rstrip('\n').split('\t') for l in open(bed_p)]
os.makedirs(out, exist_ok=True)
with open(f'{out}/subsets.summary.tsv', 'w') as o:
    o.write('list\tids\tmatched_SGD\tplaced_S288C\tregions\tregions_bp\n')
    for n, ids in L.items():
        m = [by[i.upper()] for i in ids if i.upper() in by]; p = [g for g in m if g['method'] != 'none']
        hit = [r for r in bed if any(g['contig'] == 'S288C#0#' + r[0] and int(g['start']) < int(r[2]) and int(r[1]) < int(g['end']) for g in p)]
        with open(f'{out}/{n}.ids.txt', 'w') as f: f.write('\n'.join(ids) + '\n')
        with open(f'{out}/all.subset.{n}.bed', 'w') as f: f.write(''.join('\t'.join(r) + '\n' for r in hit))
        o.write(f'{n}\t{len(ids)}\t{len(m)}\t{len(p)}\t{len(hit)}\t{sum(int(r[2]) - int(r[1]) for r in hit)}\n')
        log(f'{n}: {len(ids)} ids, {len(m)} matched to SGD, {len(p)} placed on S288C#0, {len(hit)} of {len(bed)} regions')
