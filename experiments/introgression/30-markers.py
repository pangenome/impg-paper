#!/usr/bin/env python3
"""Per Table 3 segment: placement of segment +-5 kb on each Alpechin haplotype, and D'Angiolo-style markers.
Marker: a DBVPG6765#0 position inside the segment where the primary DBVPG6765#0 -> CBS432#0 alignment has a mismatch.
Per haplotype the allele at each marker is sp (CBS432 base), sc (DBVPG6765 base), other, or na (no primary alignment base).
Usage: 30-markers.py OUT_DIR TABLE3 PROJECTION > TSV"""
import csv, re, sys, time
from collections import defaultdict
O, T3, PROJ = sys.argv[1:4]
HAPS = ["AHL", "AIE", "AVB", "CPG_1a"]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
seq, reg = {}, {}
name = None
for line in open(O + "/queries.fa"):
    if line[0] == ">":
        name, r = line[1:].split(); seq[name] = []; reg[name] = r
    else:
        seq[name].append(line.strip().upper())
seq = {k: "".join(v) for k, v in seq.items()}
log("%d query sequences" % len(seq))

def bases(paf):
    """query -> (per query position target base in query orientation or None, primary records)"""
    out, recs = {}, defaultdict(list)
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        if tags["tp"] != "P":
            continue
        recs[f[0]].append((int(f[3]) - int(f[2]), f))
    for q, rl in recs.items():
        arr = [None] * len(seq[q])
        for _, f in sorted(rl, key=lambda x: x[0]):  # longer alignments written last win
            qs, qe, strand = int(f[2]), int(f[3]), f[4]
            cs = [t[5:] for t in f[12:] if t.startswith("cs:Z:")][0]
            pos = qs if strand == "+" else qe - 1
            step = 1 if strand == "+" else -1
            for op, val in re.findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
                if op == ":":
                    for _ in range(int(val)):
                        arr[pos] = seq[q][pos]; pos += step
                elif op == "*":
                    tb = val[0].upper()
                    arr[pos] = tb if strand == "+" else tb.translate(comp); pos += step
                elif op == "+":  # bases in query, absent in target
                    for _ in range(len(val)):
                        arr[pos] = None; pos += step
            # "-" (bases in target only) does not move the query position
        out[q] = (arr, [x[1] for x in sorted(rl, key=lambda x: -x[0])])
    return out

al = {h: bases("%s/%s.paf" % (O, h)) for h in ["CBS432"] + HAPS}
t3 = list(csv.DictReader(open(T3), delimiter="\t"))
proj = {r["id"]: r for r in csv.DictReader(open(PROJ), delimiter="\t")}
cols = ["id", "length", "dangiolo_markers", "cbs432_start_table", "cbs432_start_ours", "our_markers"]
for h in HAPS:
    cols += [h + x for x in ("_placement", "_target", "_proj_overlap", "_sp", "_sc", "_other", "_na")]
print("\t".join(cols))
for r in t3:
    q = r["id"]; c, rng = reg[q].rsplit(":", 1); ws = int(rng.split("-")[0]) - 1
    s, e = int(r["DBVPG6765_start"]) - ws, int(r["DBVPG6765_end"]) - ws
    L = len(seq[q])
    row = [q, r["length"], r["markers"], r["CBS432_start"]]
    cb = al["CBS432"].get(q)
    # our CBS432 coordinate of the segment start, from the longest primary record covering it
    cstart = "NA"
    if cb:
        for f in cb[1]:
            if int(f[2]) <= s < int(f[3]) and f[5] == "CBS432#0#chr" + r["chrom"]:
                cstart = "approx %d" % (int(f[7]) + (s - int(f[2])) if f[4] == "+" else int(f[8]) - (s - int(f[2])))
                break
    row.append(cstart)
    mk = [p for p in range(s, e) if cb and cb[0][p] is not None and cb[0][p] != seq[q][p] and seq[q][p] in "ACGT" and cb[0][p] in "ACGT"]
    row.append(len(mk))
    for h in HAPS:
        a = al[h].get(q)
        if not a:
            row += ["unmapped", "NA", "NA", 0, 0, 0, len(mk)]; continue
        f = a[1][0]  # longest primary record
        qs, qe = int(f[2]), int(f[3])
        # records on the contig and strand of the longest one: query coverage of each part and target order
        same = sorted([g for g in a[1] if g[5] == f[5] and g[4] == f[4]], key=lambda g: int(g[2]))
        def cov(x, y):
            iv = sorted((max(x, int(g[2])), min(y, int(g[3]))) for g in same)
            n, end = 0, x
            for u, v in iv:
                u = max(u, end)
                if v > u:
                    n += v - u; end = v
            return n / (y - x) if y > x else 1.0
        lf, sg, rf = cov(0, s), cov(s, e), cov(e, L)
        tstarts = [int(g[7]) for g in same]
        ordered = tstarts == sorted(tstarts) if f[4] == "+" else tstarts == sorted(tstarts, reverse=True)
        elsewhere = len(a[1]) - len(same)
        ok = min(lf, sg, rf) >= 0.9 and ordered
        place = ("collinear" if ok else "not_collinear") + " flanks %.2f/%.2f seg %.2f, %d records, %d elsewhere" % (lf, rf, sg, len(same), elsewhere)
        tgt = "%s:%s-%s(%s) mapq %s" % (f[5], f[7], f[8], f[4], f[11])
        p = proj[q]
        pc, ps, pe = p[h + "#0_contig"], int(p[h + "#0_start"]), int(p[h + "#0_end"])
        # target interval of the segment itself on the longest record
        if f[4] == "+":
            ts, te = int(f[7]) + max(0, s - qs), int(f[7]) + max(0, min(e, qe) - qs)
        else:
            ts, te = int(f[8]) - max(0, min(e, qe) - qs), int(f[8]) - max(0, s - qs)
        ov = max(0, min(te, pe) - max(ts, ps)) / max(1, te - ts) if pc == f[5] else 0.0
        n = defaultdict(int)
        for pp in mk:
            b = a[0][pp]
            n["na" if b is None else "sp" if b == cb[0][pp] else "sc" if b == seq[q][pp] else "other"] += 1
        row += [place, tgt, "%.2f" % ov, n["sp"], n["sc"], n["other"], n["na"]]
    print("\t".join(map(str, row)))
log("done: %d segments" % len(t3))
