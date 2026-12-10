#!/usr/bin/env python3
"""Identity, synteny and self hits of S288C#0 records in all-vs-all PAFs (03-stats.py definitions, records in either direction).
Usage: 18-idsyn.py OUT_TSV NAME=PAF...
Per run and other haplotype h, over records between S288C#0 and h:
  records; syn_frac = S288C#0-side bp of same-chromosome records / of all records;
  blast_id = '=' / ('=' + X + I + D bp) and gc_id = '=' / ('=' + X + I/D events) over same-chromosome records (cg:Z CIGAR).
Rows with haplotype S288C#0: records between S288C#0 and itself, and in 'identity_diag' those with the same name and coordinates on both sides."""
import sys, re, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
hap = lambda s: "#".join(s.split("#")[:2]); chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
o = open(sys.argv[1], "w"); o.write("set\thaplotype\trecords\tsyn_frac\tblast_id\tgc_id\tidentity_diag\n")
for name, paf in (a.split("=", 1) for a in sys.argv[2:]):
    log(f"read {name}: {paf}")
    C = collections.defaultdict(collections.Counter); n = 0
    for l in open(paf):
        n += 1; f = l.rstrip("\n").split("\t"); hq, ht = hap(f[0]), hap(f[5])
        if "S288C#0" not in (hq, ht): continue
        if hq == ht:
            c = C["S288C#0"]; c["rec"] += 1; c["diag"] += f[0] == f[5] and f[2] == f[7] and f[3] == f[8]; continue
        h, s, e = (ht, int(f[2]), int(f[3])) if hq == "S288C#0" else (hq, int(f[7]), int(f[8]))
        same = chrom(f[0]) == chrom(f[5]); c = C[h]; c["rec"] += 1; c["bp"] += e - s
        if not same: continue
        c["sbp"] += e - s
        cg = [x[5:] for x in f[12:] if x.startswith("cg:Z:")]
        if not cg: sys.exit(f"{paf}: record {n} without cg:Z")
        for k, op in re.findall(r"(\d+)([=XIDM])", cg[0]):
            if op == "M": sys.exit(f"{paf}: record {n} CIGAR with M")
            k = int(k)
            if op == "=": c["m"] += k
            elif op == "X": c["x"] += k; c["ev"] += k
            else: c[op] += k; c["ev"] += 1
    log(f"{name}: {n} records")
    for h in sorted(C):
        c = C[h]
        if h == "S288C#0": row = f"{name}\t{h}\t{c['rec']}\tNA\tNA\tNA\t{c['diag']}"
        else: row = (f"{name}\t{h}\t{c['rec']}\t{c['sbp'] / max(c['bp'], 1):.4f}\t{c['m'] / max(c['m'] + c['x'] + c['I'] + c['D'], 1):.4f}\t"
                     f"{c['m'] / max(c['m'] + c['ev'], 1):.4f}\tNA")
        o.write(row + "\n"); log(row)
log("done")
