#!/usr/bin/env python3
"""Why D'Angiolo per-strain intervals lose their strict markers: inside each interval (DBVPG6765#0 coordinates), the D'Angiolo-style
markers (DBVPG6765#0 != CBS432#0) split by the first strict condition that fails: some S. paradoxus haplotype without a base,
the 11 S. paradoxus haplotypes disagree, S288C#0 or CPI_1c#0 without a base, S288C#0 has the S. paradoxus base, CPI_1c#0 has it; else strict.
Usage: 43-strict-lost.py STRICT_DIR STRAIN_COMPARE_TSV > TSV"""
import csv, re, sys
from collections import Counter
D, SC = sys.argv[1:3]
SPH = ["CBS432", "LL2011_012", "LL2012_001", "LL2012_016", "MSH604", "N44", "R23", "UFRJ50816", "UWOPS919171", "WX20", "YPS138"]
comp = bytes.maketrans(b"ACGTN", b"TGCAN")
seq, name = {}, None
for l in open(D + "/DBVPG6765.fa"):
    if l[0] == ">":
        name = l[1:].split()[0]; seq[name] = bytearray()
    else:
        seq[name] += l.strip().upper().encode()
def load(h):
    base = {c: bytearray(len(s)) for c, s in seq.items()}
    recs = [l.rstrip("\n").split("\t") for l in open("%s/%s.paf" % (D, h))]
    recs = sorted([f for f in recs if "tp:A:P" in f[12:] and int(f[11]) >= 5], key=lambda f: int(f[3]) - int(f[2]))
    for f in recs:
        q, qs, qe, st = f[0], int(f[2]), int(f[3]), f[4]
        cs = [x[5:] for x in f[12:] if x.startswith("cs:Z:")][0]
        qp, dq = (qs, 1) if st == "+" else (qe - 1, -1)
        for op, val in re.findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
            if op == ":":
                for _ in range(int(val)):
                    base[q][qp] = seq[q][qp]; qp += dq
            elif op == "*":
                b = val[0].upper().encode(); base[q][qp] = b[0] if st == "+" else b.translate(comp)[0]; qp += dq
            elif op == "+":
                for _ in range(len(val)):
                    base[q][qp] = 0; qp += dq
    return base
sp = [load(h) for h in SPH]; s288c = load("S288C"); cpi = load("CPI_1c")
ACGT = set(b"ACGT")
print("haplotype\tcontig\tstart\tend\tlength\tdangiolo_markers\tsp_missing\tsp_disagree\tsc_missing\ts288c_sp_base\tcpi_sp_base\tstrict")
tot = Counter()
for r in csv.DictReader(open(SC), delimiter="\t"):
    if r["kind"] != "dangiolo hom_sp, no run":
        continue
    c, a, b = r["contig"], int(r["start"]), int(r["end"])
    n = Counter()
    for p in range(a, b):
        cb = sp[0][c][p]
        if seq[c][p] not in ACGT or cb not in ACGT or cb == seq[c][p]:
            continue
        n["markers"] += 1
        if any(x[c][p] not in ACGT for x in sp[1:]):
            n["sp_missing"] += 1
        elif any(x[c][p] != cb for x in sp[1:]):
            n["sp_disagree"] += 1
        elif s288c[c][p] not in ACGT or cpi[c][p] not in ACGT:
            n["sc_missing"] += 1
        elif s288c[c][p] == cb:
            n["s288c_sp_base"] += 1
        elif cpi[c][p] == cb:
            n["cpi_sp_base"] += 1
        else:
            n["strict"] += 1
    tot.update(n)
    print("\t".join(map(str, [r["haplotype"], c, a, b, b - a] + [n[k] for k in ("markers", "sp_missing", "sp_disagree", "sc_missing", "s288c_sp_base", "cpi_sp_base", "strict")])))
print("total: %s" % dict(tot), file=sys.stderr)
