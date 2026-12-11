#!/usr/bin/env python3
"""Why is a D'Angiolo 2020 segment missed? For one caller configuration, every segment not found in any of AHL#0 AIE#0 AVB#0 CPG_1a#0
gets the cause of the haplotype that came closest, in this order (the first that applies):
  short:      some windows are donor windows, but no kept segment overlaps the projection (run below the minimum or broken)
  identity:   the rank-1 target is S. paradoxus and beats the S. cerevisiae reference by the margin, but is below --min-donor
  margin:     the rank-1 target is S. paradoxus but beats the S. cerevisiae reference by less than the margin
  masked:     a S. paradoxus target is at least 0.95 identical, but a S. cerevisiae target scores as high or higher (names given)
  sc_like:    S. paradoxus targets align, all below 0.95 identity, and S. cerevisiae targets score higher (the haplotype looks
              S. cerevisiae there: the strain does not carry the segment, or the donor is not in the panel)
  no_sp:      no window of the projection has any S. paradoxus row
Also reported: segment length, terminal or interstitial, projection within 30 kb of a contig end.
Usage: 23-opt-missed.py UNTANGLE_DIR SPECIES CLADES FAI PROJECTION SEGMENTS_TSV MODE METRIC SCREF MIND MARGIN > TSV
SEGMENTS_TSV: kept segments (contig, start, end, donor) of the configuration, from 17-opt-grid.py --dump."""
import collections, statistics, sys, time

udir, spf, cladef, faif, projf, segf, mode, metric, scref, mind, margin = sys.argv[1:12]
m = 0 if metric == "jaccard" else 1
margin = float(margin)
QS = ["AHL#0", "AIE#0", "AVB#0", "CPG_1a#0"]


def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr, flush=True)


def hap(n):
    return "#".join(n.split("#")[:2])


sp = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split()[1][:3] for l in open(spf)}
clade = dict(l.rstrip("\n").split("\t") for l in open(cladef))
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(faif)}
rows = [l.rstrip("\n").split("\t") for l in open(projf)]
proj = [dict(zip(rows[0], r)) for r in rows[1:]]
kept = collections.defaultdict(list)
for l in open(segf):
    c, a, b, d = l.rstrip("\n").split("\t")
    kept[c].append((int(a), int(b), d))
md = None if mind == "none" else (mind.split(":")[0], float(mind.split(":")[1]))
out = []
for q in QS:
    cq = clade[q.split("#")[0]]
    excl = {h for h in sp if h != q and (mode == "clade" and (h.split("#")[0] == q.split("#")[0] or (cq != "NA" and clade.get(h.split("#")[0]) == cq)))}
    sct = [h for h in sp if sp[h] == "cer" and h != q and h not in excl]
    win = collections.defaultdict(dict)
    for l in open("%s/%s.bedpe" % (udir, q.replace("#", "-"))):
        if l.startswith("#"):
            continue
        f = l.split("\t")
        h = hap(f[3])
        if h == q or h in excl:
            continue
        d = win[f[0], int(f[1]), int(f[2])]
        jac = float(f[6])
        if h not in d or jac > d[h][0]:
            d[h] = (jac, float(f[10]), f[9] == "1")
    byc = collections.defaultdict(list)
    for k in win:
        byc[k[0]].append(k)
    for p in proj:
        c, a, b = p[q + "_contig"], int(p[q + "_start"]), int(p[q + "_end"])
        found = any(s < b and e > a and d == "Sp" for s, e, d in kept[c])
        cls = collections.Counter()
        ex = {}
        maskers = collections.Counter()
        for k in sorted(byc[c]):
            if not (k[1] < b and k[2] > a):
                continue
            d = win[k]
            r1 = [h for h, v in d.items() if v[2]]
            h1 = r1[0] if r1 else max(d, key=lambda h: d[h][0])
            spv = [(v[0], v[1], h) for h, v in d.items() if sp[h] == "par"]
            scv = sorted([d[h][m] if h in d else 0.0 for h in sct], reverse=True)
            scbest = max([(v[0], h) for h, v in d.items() if sp[h] == "cer"], default=(0.0, "none"))
            ref = scv[0] if scref == "best" else statistics.median(scv) if scref == "median" else (scv[int(scref[1:]) - 1] if len(scv) >= int(scref[1:]) else 0.0)
            if not spv:
                k_ = "no_sp"
            elif sp[h1] == "par":
                if d[h1][m] - ref < margin:
                    k_ = "margin"
                elif md and d[h1][0 if md[0] == "jaccard" else 1] < md[1]:
                    k_ = "identity"
                else:
                    k_ = "donor"
            else:
                bsp = max(spv)
                if bsp[1] >= 0.95:
                    k_ = "masked"
                    maskers[scbest[1]] += 1
                else:
                    k_ = "sc_like"
            cls[k_] += 1
            if k_ not in ex:
                bsp = max(spv) if spv else (0, 0, "none")
                ex[k_] = "%s:%d-%d rank1 %s %.3f/%.3f, best S.par %s %.3f/%.3f, best S.cer %s %.3f, S.cer reference %.3f" % (
                    k[0], k[1], k[2], h1, d[h1][0], d[h1][1], bsp[2], bsp[0], bsp[1], scbest[1], scbest[0], ref)
        out.append(dict(id=p["id"], q=q, found=found, cls=cls, ex=ex, maskers=maskers, length=int(p["length"]), position=p["position"],
                        end=min(a, lens[c] - b) < 30000))
print("id\tlength\tposition\tend30kb\tcause\thaplotype\twindows_by_class\tmaskers\texample")
order = ["short", "identity", "margin", "masked", "sc_like", "no_sp"]
causes = collections.Counter()
for sid in [p["id"] for p in proj]:
    rs = [r for r in out if r["id"] == sid]
    if any(r["found"] for r in rs):
        continue
    best = None
    for cause in order:
        key = "donor" if cause == "short" else cause
        cand = [r for r in rs if r["cls"][key] > 0]
        if cand:
            best = (cause, max(cand, key=lambda r: r["cls"][key]))
            break
    if best is None:
        best = ("no_windows", rs[0])
    cause, r = best
    causes[cause] += 1
    key = "donor" if cause == "short" else cause
    print("%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s" % (sid, r["length"], r["position"], "yes" if any(x["end"] for x in rs) else "no", cause, r["q"],
          ",".join("%s:%d" % kv for kv in sorted(r["cls"].items())), ",".join("%s:%d" % kv for kv in r["maskers"].most_common(3)), r["ex"].get(key, "")))
log("missed segments by cause: %s (%d missed of %d)" % (dict(causes), sum(causes.values()), len(proj)))
