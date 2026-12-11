#!/usr/bin/env python3
"""Recall of the 114 Alpechin S. paradoxus segments of D'Angiolo 2020 Supp. Table 3 (DBVPG6765 coordinates) by the introgression calls
on the 4 ScRAP Alpechin haplotypes, and calls outside them.
Usage: 11-ctl-recall.py WORKDIR TABLE3_TSV "ALPECHIN HAPS" MINLENS LABELS
Projection: untangle of DBVPG6765#0 against all other haplotypes (WORKDIR/untangle/all/untangle/DBVPG6765-0.bedpe, 1 kb windows):
for a segment, every DBVPG6765 window that overlaps it gives its best-scoring interval on the Alpechin haplotype; the segment projects onto
the contig holding most of those intervals, as the span from the first to the last of them there.
A segment is found in a haplotype when a kept S. paradoxus call overlaps its projection; overlap bp is called bp inside the projection.
Table 3 is the union of the Alpechin strains (largest event kept), so no single strain is expected to carry every segment
(D'Angiolo 2020: 467,265-583,627 bp per strain of 902,805 bp in total): we report recall per haplotype and in at least one of the 4.
Calls outside every projection are split into within 30 kb of a contig end (subtelomeres, excluded from Table 3) and interior."""
import collections, sys, time

def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), flush=True)

def hap(n):
    return "#".join(n.split("#")[:2])

def ov(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]))

W, t3, alp, minlens, labels = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4].split(","), sys.argv[5].split(",")
END = 30000
rows = [l.rstrip("\n").split("\t") for l in open(t3)]
segs = [dict(zip(rows[0], r)) for r in rows[1:]]
for s in segs:
    s["start"], s["end"], s["len"] = int(s["DBVPG6765_start"]), int(s["DBVPG6765_end"]), int(s["length"])
    s["bin"] = "<2kb" if s["len"] < 2000 else "2-5kb" if s["len"] < 5000 else "5-10kb" if s["len"] < 10000 else ">=10kb"
log("Table 3: %d segments, %d bp; bins %s; positions %s" % (len(segs), sum(s["len"] for s in segs),
    dict(collections.Counter(s["bin"] for s in segs)), dict(collections.Counter(s["position"] for s in segs))))
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(W + "/input/ctl.fa.fai")}
# DBVPG6765 windows -> best interval per target haplotype
proj_w = collections.defaultdict(dict)  # (dbvpg contig, wstart) -> hap -> (score, contig, s, e)
n = 0
for l in open(W + "/untangle/all/untangle/DBVPG6765-0.bedpe"):
    if l.startswith("#"):
        continue
    f = l.split("\t")
    h = hap(f[3])
    if h not in alp:
        continue
    n += 1
    k, sc = (f[0], int(f[1])), float(f[6])
    if h not in proj_w[k] or sc > proj_w[k][h][0]:
        proj_w[k][h] = (sc, f[3], int(f[4]), int(f[5]))
log("DBVPG6765 BEDPE rows with an Alpechin target: %d, windows %d" % (n, len(proj_w)))
proj = {}  # (seg id, hap) -> (contig, s, e) or None
for s in segs:
    c = "DBVPG6765#0#chr" + s["chrom"]
    ws = [k for k in proj_w if k[0] == c and k[1] < s["end"] and k[1] + 1000 > s["start"]]
    for h in alp:
        iv = [proj_w[k][h] for k in ws if h in proj_w[k]]
        if not iv:
            proj[s["id"], h] = None
            continue
        bc = collections.Counter()
        for _, tc, a, b in iv:
            bc[tc] += b - a
        tc = bc.most_common(1)[0][0]
        a = min(x[2] for x in iv if x[1] == tc)
        b = max(x[3] for x in iv if x[1] == tc)
        proj[s["id"], h] = (tc, a, b)
for h in alp:
    ok = [s for s in segs if proj[s["id"], h]]
    log("%s: %d of %d segments projected, projected span %d bp (Table 3 length of those %d bp)" % (
        h, len(ok), len(segs), sum(proj[s["id"], h][2] - proj[s["id"], h][1] for s in ok), sum(s["len"] for s in ok)))
with open(W + "/recall.projection.tsv", "w") as out:
    out.write("id\tchrom\tDBVPG6765_start\tDBVPG6765_end\tlength\tposition\tbin\t" + "\t".join("%s_contig\t%s_start\t%s_end" % (h, h, h) for h in alp) + "\n")
    for s in segs:
        out.write("%s\t%s\t%d\t%d\t%d\t%s\t%s\t" % (s["id"], s["chrom"], s["start"], s["end"], s["len"], s["position"], s["bin"]) +
                  "\t".join("%s\t%d\t%d" % proj[s["id"], h] if proj[s["id"], h] else "NA\tNA\tNA" for h in alp) + "\n")

def calls(label, L, q):
    out = []
    for l in open("%s/calls/min%s/segments.%s.%s.tsv" % (W, L, label, q.replace("#", "-"))):
        f = l.rstrip("\n").split("\t")
        if f[0] == "query" or f[11] != "yes":
            continue
        out.append((f[0], int(f[1]), int(f[2]), f[4], f[5], float(f[9])))
    return out

queries = [l.split("\t")[0] for l in open(W + "/input/ctl.species.tsv") if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"]
seg_out = open(W + "/recall.segments.tsv", "w")
seg_out.write("label\tmin_length\thaplotype\tid\tlength\tposition\tbin\tprojected_bp\tcalled_overlap_bp\tfound\n")
sum_out = open(W + "/recall.summary.tsv", "w")
sum_out.write("label\tmin_length\tscope\tgroup\tsegments\tprojected\tfound\trecall\tprojected_bp\tcalled_overlap_bp\tbp_recall\n")
fal_out = open(W + "/recall.outside.tsv", "w")
fal_out.write("label\tmin_length\thaplotype\tdonor\tcalls\tcalled_bp\tinside_projection_bp\toutside_calls\toutside_bp\toutside_end30kb_calls\toutside_end30kb_bp\toutside_interior_calls\toutside_interior_bp\n")
for label in labels:
    for L in minlens:
        found = {}
        for h in alp:
            cs = [c for c in calls(label, L, h) if c[3] == "Sp"]
            for s in segs:
                p = proj[s["id"], h]
                o = sum(ov((c[1], c[2]), (p[1], p[2])) for c in cs if c[0] == p[0]) if p else 0
                found[s["id"], h] = (p is not None, o > 0, (p[2] - p[1]) if p else 0, o)
                seg_out.write("%s\t%s\t%s\t%s\t%d\t%s\t%s\t%d\t%d\t%s\n" % (label, L, h, s["id"], s["len"], s["position"], s["bin"],
                              (p[2] - p[1]) if p else 0, o, "NA" if not p else ("yes" if o else "no")))
        groups = [("all", lambda s: True)] + [(b, (lambda b: lambda s: s["bin"] == b)(b)) for b in ("<2kb", "2-5kb", "5-10kb", ">=10kb")] + \
                 [(p, (lambda p: lambda s: s["position"] == p)(p)) for p in ("Interstitial", "Terminal")]
        for scope in alp + ["any_of_4"]:
            for g, fn in groups:
                ss = [s for s in segs if fn(s)]
                if scope == "any_of_4":
                    pj = [s for s in ss if any(found[s["id"], h][0] for h in alp)]
                    fd = [s for s in pj if any(found[s["id"], h][1] for h in alp)]
                    pbp = sum(max(found[s["id"], h][2] for h in alp) for s in pj)
                    obp = sum(max(found[s["id"], h][3] for h in alp) for s in pj)
                else:
                    pj = [s for s in ss if found[s["id"], scope][0]]
                    fd = [s for s in pj if found[s["id"], scope][1]]
                    pbp = sum(found[s["id"], scope][2] for s in pj)
                    obp = sum(found[s["id"], scope][3] for s in pj)
                sum_out.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%s\n" % (label, L, scope, g, len(ss), len(pj), len(fd),
                              "%.3f" % (len(fd) / len(pj)) if pj else "NA", pbp, obp, "%.3f" % (obp / pbp) if pbp else "NA"))
                if g == "all":
                    log("%s min %s %s: %d of %d projected segments found (%.3f), %d of %d projected bp called (%.3f)" % (
                        label, L, scope, len(fd), len(pj), len(fd) / len(pj) if pj else 0, obp, pbp, obp / pbp if pbp else 0))
        # calls outside the projections, every S. cerevisiae query
        for q in queries:
            for d in ("Sp", "Sk"):
                cs = [c for c in calls(label, L, q) if c[3] == d]
                pr = [proj[s["id"], q] for s in segs if q in alp and proj[s["id"], q]]
                ins = [sum(ov((c[1], c[2]), (p[1], p[2])) for p in pr if p[0] == c[0]) for c in cs] if d == "Sp" else [0] * len(cs)
                outc = [(c, c[2] - c[1] - i) for c, i in zip(cs, ins) if c[2] - c[1] - i > 0]
                endc = [(c, b) for c, b in outc if c[1] < END or c[2] > lens[c[0]] - END]
                intc = [(c, b) for c, b in outc if not (c[1] < END or c[2] > lens[c[0]] - END)]
                fal_out.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n" % (label, L, q, d, len(cs), sum(c[2] - c[1] for c in cs), sum(ins),
                              len(outc), sum(b for _, b in outc), len(endc), sum(b for _, b in endc), len(intc), sum(b for _, b in intc)))
                if cs:
                    log("%s min %s %s %s: %d calls %d bp, inside projections %d bp, outside %d calls %d bp (%d within %d bp of an end, %d bp interior)" % (
                        label, L, q, d, len(cs), sum(c[2] - c[1] for c in cs), sum(ins), len(outc), sum(b for _, b in outc), len(endc), END, sum(b for _, b in intc)))
log("end")
