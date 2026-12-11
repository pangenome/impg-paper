#!/usr/bin/env python3
"""Write clades.tsv (strain as in the PanSN FASTA, ScRAP phylogenetic clade) for every strain of scrap135-outgroups.fa.
Clade: ScRAP Supp. Table 2 (O'Donnell 2023, experiments/yeast235/scrap.MOESM4.xlsx, column Phylogenetic_clade), matched by standardized
name (CPG_1a matches CPG); NA for strains without a row or with clade NA; outgroup species get NA (only their own strain is excluded).
Usage: 14-clades.py XLSX FAI SPECIES_TSV > clades.tsv"""
import sys, openpyxl
xlsx, fai, sptsv = sys.argv[1:4]
ws = openpyxl.load_workbook(xlsx, read_only=True)["Supp Table 2"]
rows = list(ws.iter_rows(min_row=3, values_only=True))
h = list(rows[0])
cl = {r[h.index("Standardized_name")]: r[h.index("Phylogenetic_clade")] for r in rows[1:] if r[h.index("Standardized_name")]}
sp = dict(l.rstrip("\n").split("\t") for l in open(sptsv))
strains = sorted({l.split("\t")[0].split("#")[0] for l in open(fai)})
n = {"clade": 0, "NA": 0}
for s in strains:
    hs = [k for k in sp if k.split("#")[0] == s]
    c = "NA"
    if hs and sp[hs[0]] == "Saccharomyces cerevisiae":
        m = [k for k in cl if s == k or s.startswith(k + "_")]
        if len(m) > 1:
            raise SystemExit("strain %s matches several ScRAP names %s" % (s, m))
        c = str(cl[m[0]]) if m and cl[m[0]] not in (None, "NA") else "NA"
    n["NA" if c == "NA" else "clade"] += 1
    print("%s\t%s" % (s, c))
print("strains %d, with a clade %d, NA %d" % (len(strains), n["clade"], n["NA"]), file=sys.stderr)
