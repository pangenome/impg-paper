#!/usr/bin/env python3
"""Published truth: the D'Angiolo 2020 per-strain intervals (Extended Data Fig. 1a source data, MOESM7 FigS1a, DBVPG6765 coordinates)
of AHL, AIE, AVB and CPG, used as published (no filtering, no merging, no dropping), lifted to the ScRAP haplotypes AHL#0, AIE#0, AVB#0,
CPG_1a#0 through the minimap2 asm20 alignments of DBVPG6765#0 to each haplotype (31-pertruth.sh, independent of impg and FastGA).
Lift: primary records with mapq >= 5 (as 30-markers.sh), the longest record wins where primary records overlap; every interval base
with an aligned haplotype base is projected; the interval goes to the haplotype contig that receives most of its bases, from the
lowest to the highest projected position there. Start is read as 1-based (BED start = Start - 1), End as inclusive.
An interval with no projected base is kept with hap_contig "unmapped" (it counts as missed), with the reason from all its records.
Usage: 48-lift-published.py FIGS1A PAF_DIR DBVPG_FAI STATE OUT_TSV   (STATE: hom or het)"""
import re, sys, time
from collections import Counter, defaultdict
FS, PD, FAI, STATE, OUT = sys.argv[1:6]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
H = {"AHL": "AHL", "AIE": "AIE", "AVB": "AVB", "CPG": "CPG_1a"}
want = {"hom": "Homozygous S. paradoxus", "het": "Heterozygous S. cerevisiae/S. paradoxus"}[STATE]
flen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
iv = defaultdict(list)
for l in list(open(FS))[1:]:
    s, c, a, b, st = l.rstrip("\n").split("\t")
    if s in H and st == want:
        q = "DBVPG6765#0#" + c
        assert q in flen and 1 <= int(a) <= int(b) <= flen[q], l
        iv[H[s]].append((q, int(a) - 1, int(b)))
log("%s intervals: %s" % (want, ", ".join("%s %d" % (h, len(v)) for h, v in iv.items())))
out = open(OUT, "w")
out.write("haplotype\tdbvpg_contig\tdbvpg_start\tdbvpg_end\tsp_markers\tsc_markers_inside\thap_contig\thap_start\thap_end\tdbvpg_contigs\tsegments\tlength\tmapped_bp\tmapped_frac\thap_contigs\thap_span\treason\n")
for h, ivs in iv.items():
    recs = [l.rstrip("\n").split("\t") for l in open("%s/%s.paf" % (PD, h))]
    need = defaultdict(set)
    for q, a, b in ivs:
        need[q].update(range(a, b))
    tmap = {}  # (q, pos) -> (target, tpos)
    prim = sorted([f for f in recs if "tp:A:P" in f[12:] and int(f[11]) >= 5], key=lambda f: int(f[3]) - int(f[2]))
    for f in prim:
        q, qs, qe, st, t, ts = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7])
        if not any(qs <= x < qe for x in need[q]):
            continue
        cs = [x[5:] for x in f[12:] if x.startswith("cs:Z:")][0]
        qp, tp, dq = (qs if st == "+" else qe - 1), ts, (1 if st == "+" else -1)
        for op, val in re.findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
            n = int(val) if op == ":" else 1 if op == "*" else len(val)
            if op in ":*":
                for _ in range(n):
                    if qp in need[q]:
                        tmap[(q, qp)] = (t, tp)
                    qp += dq; tp += 1
            elif op == "+":
                for _ in range(n):
                    if qp in need[q]:
                        tmap[(q, qp)] = None  # a longer record leaves this base without a haplotype base
                    qp += dq
            else:
                tp += n
    rc = Counter()
    for q, a, b in ivs:
        pos = [tmap.get((q, p)) for p in range(a, b)]
        pos = [x for x in pos if x]
        byt = defaultdict(list)
        for t, p in pos:
            byt[t].append(p)
        if byt:
            t = max(byt, key=lambda k: len(byt[k])); x, y = min(byt[t]), max(byt[t]) + 1
            reason = "mapped"
        else:
            ov = [f for f in recs if f[0] == q and int(f[2]) < b and int(f[3]) > a]
            reason = ("no minimap2 record" if not ov else "only secondary records" if not any("tp:A:P" in f[12:] for f in ov)
                      else "only primary records with mapq < 5" if all(int(f[11]) < 5 for f in ov if "tp:A:P" in f[12:]) else "aligned only as insertions")
            t, x, y = "unmapped", 0, 0
        rc[reason] += 1
        out.write("\t".join(map(str, [h, q, a, b, "NA", "NA", t, x, y, q, "-", b - a, len(pos), "%.4f" % (len(pos) / (b - a)),
                                      len(byt), y - x, reason])) + "\n")
    log("%s: %d intervals, %s" % (h, len(ivs), dict(rc)))
log("wrote " + OUT)
