#!/usr/bin/env python3
"""List indels of at least MIN bp inside single '+' strand FastGA PAF records between S288C#0 and another haplotype, with FLANK bp aligned on both sides in the same record.
Output (TSV): S288C query region (event +- FLANK), the expected allele on the other haplotype (the same record's projection of the query region), the indel size on each axis.
Usage: find_svs.py PAF MIN FLANK N EXCLUDE [REF] > svs.tsv
REF (default S288C#0#) is the prefix of the query-side sequence; REF=any uses the PAF query of every record (any pair of haplotypes).
Picks N events, largest first: N/2 with the extra sequence on S288C#0, N/2 with it on the other haplotype; one per 100 kb of S288C; none overlapping EXCLUDE (comma-separated S288C regions, e.g. the Fig. 2 regions)."""
import sys, re
hap = lambda s: "#".join(s.split("#")[:2])
paf, MIN, FLANK, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
REF = sys.argv[6] if len(sys.argv) > 6 else "S288C#0#"
EXC = [(r.rsplit(":", 1)[0], *map(int, r.rsplit(":", 1)[1].split("-"))) for r in sys.argv[5].split(",")]
ev = []
n_rec = n_ops = 0
for l in open(paf):
    f = l.rstrip("\n").split("\t")
    if f[4] != "+": continue
    if REF != "any" and f[0].startswith(REF) == f[5].startswith(REF): continue
    if REF == "any" and hap(f[0]) == hap(f[5]): continue
    cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
    if cg is None: sys.exit(f"record without cg:Z: {f[:12]}")
    ops = [(int(n), o) for n, o in re.findall(r"(\d+)([=XMID])", cg)]
    if not any(o in "ID" and n >= MIN for n, o in ops): continue
    n_rec += 1
    sq = REF == "any" or f[0].startswith(REF)  # reference side on the PAF query axis
    # walk: list of (q, t) breakpoints
    q, t = int(f[2]), int(f[7]); pts = [(q, t, None, 0)]
    for n, o in ops:
        if o in "=XM": q += n; t += n
        elif o == "I": q += n
        else: t += n
        pts.append((q, t, o, n))
    for i in range(1, len(pts)):
        q1, t1, o, n = pts[i]
        if o not in "ID" or n < MIN: continue
        n_ops += 1
        q0, t0 = pts[i - 1][:2]
        s0, s1 = (q0, q1) if sq else (t0, t1)      # S288C axis span of the event
        o0, o1 = (t0, t1) if sq else (q0, q1)      # other axis span
        def proj(x):  # S288C coordinate -> other coordinate, linear inside match runs
            for j in range(1, len(pts)):
                a, b = (pts[j-1][0], pts[j][0]) if sq else (pts[j-1][1], pts[j][1])
                c, d = (pts[j-1][1], pts[j][1]) if sq else (pts[j-1][0], pts[j][0])
                if a <= x <= b and pts[j][2] in "=XM": return c + (x - a)
            return None
        rs, re_ = s0 - FLANK, s1 + FLANK
        ps, pe = proj(rs), proj(re_)
        if ps is None or pe is None: continue  # flank not inside a match run of this record
        sname, oname = (f[0], f[5]) if sq else (f[5], f[0])
        ev.append((max(s1 - s0, o1 - o0), sname, rs, re_, oname, ps, pe, s1 - s0, o1 - o0))
print(f"records with an indel >= {MIN}: {n_rec}; indels: {n_ops}; with {FLANK} bp matched flanks both sides: {len(ev)}", file=sys.stderr)
ev.sort(key=lambda e: -e[0])
print("name\tquery\tother_hap\texpected\tref_indel_bp\tother_indel_bp")
picked = []
for side in (0, 1):  # 0: extra sequence on S288C#0, 1: on the other haplotype
    k = 0
    for e in ev:
        if (e[8] > e[7]) != bool(side): continue
        if any(c == e[1] and e[2] < b and e[3] > a for c, a, b in EXC):
            print(f"skip {e[1]}:{e[2]}-{e[3]} {e[4]}: overlaps an excluded region", file=sys.stderr); continue
        if any(hap(p[1]) == hap(e[1]) and p[1] == e[1] and abs(p[2] - e[2]) < 100000 for p in picked): continue
        if any(hap(p[4]) == hap(e[1]) and hap(p[1]) == hap(e[4]) and abs(p[0] - e[0]) < 100 for p in picked): continue  # same event seen from the other haplotype
        picked.append(e); k += 1
        oh = hap(e[4])
        print(f"SV{len(picked)}\t{e[1]}:{e[2]}-{e[3]}\t{oh}\t{e[4]}:{e[5]}-{e[6]}\t{e[7]}\t{e[8]}")
        if k == N // 2: break
for e in ev: print("all", *e, sep="\t", file=sys.stderr)
