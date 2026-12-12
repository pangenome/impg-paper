#!/usr/bin/env python3
"""Cause of each marker run that a caller configuration missed (33-runscore.py MISSED_OUT), from the untangle BEDPE windows over the run
and the all-pairs PAF. Causes, first that applies:
  not_aligned  no PAF record of the haplotype contig (query or target side) overlaps the run
  no_rows      PAF records overlap but untangle reports no window row over the run
  no_sp        no S. paradoxus target in any window over the run (rows exist)
  short        some window over the run is a donor window, so the segment was dropped by the minimum length
  masked       a window over the run has an S. cerevisiae rank-1 target (named, same clade or not)
  margin       rank-1 is S. paradoxus in some window but below the S. cerevisiae reference + margin (or the min-donor threshold)
Flags: shorter_than_window (run < window), end30kb (run within 30 kb of a contig end).
Usage: 34-run-missed.py MISSED_TSV UNTANGLE_DIR SPECIES CLADES FAI PAF MODE METRIC SCREF MIND MARGIN WINDOW > TSV"""
import sys, time, statistics
from collections import defaultdict, Counter
MIS, UD, SPF, CLF, FAI, PAF, MODE, METRIC, SCREF, MIND, MARGIN, WIN = sys.argv[1:13]
MARGIN, WIN = float(MARGIN), int(WIN)
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
hap = lambda n: "#".join(n.split("#")[:2])
species = {}
for l in open(SPF):
    h, s = l.rstrip("\n").split("\t"); g, sp = s.split()[:2]
    species[h] = g[0] + sp[0] if sp[0] in "ckp" else g[0] + sp[:3]
clade = dict(l.rstrip("\n").split("\t") for l in open(CLF))
flen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
mis = [l.rstrip("\n").split("\t") for l in open(MIS)][1:]
want = defaultdict(list)
for m in mis:
    want[m[1]].append((int(m[2]), int(m[3])))
paf = defaultdict(int)
for l in open(PAF):
    f = l.split("\t", 9)
    for c, a, b in ((f[0], int(f[2]), int(f[3])), (f[5], int(f[7]), int(f[8]))):
        for x, y in want.get(c, []):
            if a < y and b > x:
                paf[c, x, y] += 1
rows = defaultdict(list)  # (contig, run start, run end) -> windows: {(ws, we): {hap: (jac, idn, rank1)}}
for q in sorted({hap(c) for c in want}):
    for l in open("%s/%s.bedpe" % (UD, q.replace("#", "-"))):
        if l[0] == "#":
            continue
        f = l.split("\t")
        if f[0] not in want:
            continue
        ws, we = int(f[1]), int(f[2])
        for x, y in want[f[0]]:
            if ws < y and we > x:
                d = dict(rows[f[0], x, y]).get((ws, we)) or {}
                h = hap(f[3])
                if h != q and (h not in d or float(f[6]) > d[h][0]):
                    d[h] = (float(f[6]), float(f[10]), f[9] == "1")
                rows[f[0], x, y] = [w for w in rows[f[0], x, y] if w[0] != (ws, we)] + [((ws, we), d)]
print("haplotype\tcontig\tstart\tend\tlength\tsp_markers\tsegments\tcause\tshorter_than_window\tend30kb\tpaf_records\twindows\tdetail")
cnt, ex = Counter(), {}
for m in mis:
    h, c, a, b = m[0], m[1], int(m[2]), int(m[3])
    q = hap(c); st = clade.get(q.split("#")[0])
    excl = {x for x in species if x != q and (x.split("#")[0] == q.split("#")[0] or (MODE == "clade" and st != "NA" and clade.get(x.split("#")[0]) == st))}
    W = sorted(rows.get((c, a, b), []))
    k = 0 if METRIC == "jaccard" else 1
    states, masker, det = [], Counter(), []
    for (ws, we), d in W:
        al = {x: v for x, v in d.items() if x not in excl}
        if not al:
            states.append("none"); continue
        r1 = [x for x, v in al.items() if v[2]]
        r1 = r1[0] if r1 else max(al, key=lambda x: (al[x][0], x))
        scv = sorted([v[k] for x, v in al.items() if species[x] == "Sc"], reverse=True)
        ref = scv[0] if SCREF == "best" else statistics.median(scv) if SCREF == "median" and scv else (scv[int(SCREF[1:]) - 1] if len(scv) >= int(SCREF[1:]) else 0.0) if SCREF[0] == "k" else 0.0
        spx = [v for x, v in al.items() if species[x] == "Sp"]
        bsp = max(spx, key=lambda v: v[k]) if spx else None
        if species[r1] == "Sc":
            states.append("masked"); masker["%s%s" % (r1, "(same clade)" if clade.get(r1.split("#")[0]) == st and st != "NA" else "")] += 1
        elif species[r1] != "Sp":
            states.append("other_donor")
        else:
            ok = al[r1][k] - ref >= MARGIN
            if MIND != "none":
                mt, v = MIND.split(":"); ok &= al[r1][0 if mt == "jaccard" else 1] >= float(v)
            states.append("donor" if ok else "margin")
        if len(det) < 3:
            det.append("%d-%d r1 %s %.3f/%.3f best Sp %s ref %.3f" % (ws, we, r1, al[r1][0], al[r1][1], "%.3f/%.3f" % bsp[:2] if bsp else "none", ref))
    sc = Counter(states)
    if paf[c, a, b] == 0:
        cause = "not_aligned"
    elif not W:
        cause = "no_rows"
    elif not any(any(species[x] == "Sp" for x in d) for _, d in W):
        cause = "no_sp"
    elif sc["donor"]:
        cause = "short"
    elif sc["masked"]:
        cause = "masked"
    else:
        cause = "margin"
    e30 = min(a, flen[c] - b) < 30000
    cnt[cause, e30] += 1
    ex.setdefault(cause, "%s %s:%d-%d (%d bp, %s S. paradoxus markers): %s" % (h, c, a, b, b - a, m[5], "; ".join(det) or "no windows"))
    print("\t".join(map(str, [h, c, a, b, b - a, m[5], m[9], cause, int(b - a < WIN), int(e30), paf[c, a, b], dict(sc),
                              "; ".join(det) + (" | maskers " + ",".join("%s:%d" % kv for kv in masker.most_common()) if masker else "")])))
for cause in sorted({k[0] for k in cnt}):
    log("%s: %d interior, %d within 30 kb of an end; example %s" % (cause, cnt[cause, False], cnt[cause, True], ex[cause]))
