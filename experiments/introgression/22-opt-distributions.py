#!/usr/bin/env python3
"""Donor similarity in the windows the caller has to separate, before choosing thresholds (impg untangle -w 1k -n 0).
Per window with a donor-species rank-1 target (S. paradoxus or S. kudriavzevii): rank-1 Jaccard and identity, best S. cerevisiae Jaccard
and identity (identity of the best-Jaccard interval of each haplotype), and the margins (rank 1 minus best S. cerevisiae).
Groups: tune_true / hold_true = windows inside the D'Angiolo 2020 projections of AHL#0 AIE#0 / AVB#0 CPG_1a#0 (ctl panel, same clade
excluded); tune_outside_interior = AHL#0 AIE#0 windows outside the projections and more than 30 kb from a contig end;
y12_endcalls = windows of the three end calls (y12, all targets); y12_AIS = windows inside ais_expected.tsv (y12, all targets).
Usage: 22-opt-distributions.py UNTANGLE_ROOT PROJECTION CLADES AIS ENDCALLS FAI_CTL FAI_Y12 SPECIES_CTL SPECIES_Y12 > TSV"""
import collections, sys, time
import numpy as np

root, projf, cladef, aisf, endf, fai_c, fai_y, sp_c, sp_y = sys.argv[1:10]


def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr, flush=True)


def hap(n):
    return "#".join(n.split("#")[:2])


def species(f):
    return {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split()[1][:3] for l in open(f)}


clade = dict(l.rstrip("\n").split("\t") for l in open(cladef))


def windows(path, q, sp, excl):
    """window -> (rank-1 hap species, jac, idn, best Sc jac, best Sc idn) with rank 1 = BEDPE rank 1 if allowed, else best printed score."""
    w = collections.OrderedDict()
    for l in open(path):
        if l.startswith("#"):
            continue
        f = l.split("\t")
        h = hap(f[3])
        if h == q or h in excl:
            continue
        k = (f[0], int(f[1]), int(f[2]))
        d = w.setdefault(k, {})
        jac, idn = float(f[6]), float(f[10])
        if h not in d or jac > d[h][0]:
            d[h] = (jac, idn, f[9] == "1")
    out = {}
    for k, d in w.items():
        r1 = [h for h, v in d.items() if v[2]]
        h1 = r1[0] if r1 else max(d, key=lambda h: d[h][0])
        sc = [v for h, v in d.items() if sp[h] == "cer"]
        out[k] = (sp[h1], d[h1][0], d[h1][1], max([v[0] for v in sc], default=0.0), max([v[1] for v in sc], default=0.0))
    return out


rows = [l.rstrip("\n").split("\t") for l in open(projf)]
proj = collections.defaultdict(list)
for r in rows[1:]:
    d = dict(zip(rows[0], r))
    for q in ("AHL#0", "AIE#0", "AVB#0", "CPG_1a#0"):
        proj[q].append((d[q + "_contig"], int(d[q + "_start"]), int(d[q + "_end"])))
ais = collections.defaultdict(list)
for l in list(open(aisf))[1:]:
    c, a, b = l.split("\t")[:3]
    ais[hap(c)].append((c, int(a), int(b)))
endr = collections.defaultdict(list)
for l in list(open(endf))[1:]:
    c, a, b = l.split("\t")[:3]
    endr[hap(c)].append((c, int(a), int(b)))
groups = collections.defaultdict(list)


def inside(k, iv):
    return any(c == k[0] and k[1] < b and k[2] > a for c, a, b in iv)


spc, spy = species(sp_c), species(sp_y)
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai_c)}
for q in ("AHL#0", "AIE#0", "AVB#0", "CPG_1a#0"):
    excl = {h for h in spc if h != q and clade.get(h.split("#")[0]) == clade[q.split("#")[0]]}
    w = windows("%s/ctl/w1k/untangle/%s.bedpe" % (root, q.replace("#", "-")), q, spc, excl)
    g = "tune" if q in ("AHL#0", "AIE#0") else "hold"
    for k, v in w.items():
        if inside(k, proj[q]):
            groups[g + "_true"].append(v)
        elif k[1] >= 30000 and k[2] <= lens[k[0]] - 30000 and g == "tune":
            groups["tune_outside_interior"].append(v)
for q in ("AIS#1", "AIS#2", "CIH#1", "ABA#0"):
    w = windows("%s/y12/w1k/untangle/%s.bedpe" % (root, q.replace("#", "-")), q, spy, set())
    for k, v in w.items():
        if inside(k, ais[q]):
            groups["y12_AIS"].append(v)
        if inside(k, endr[q]):
            groups["y12_endcalls"].append(v)
print("group\twindows\tdonor_rank1_windows\tstatistic\tp05\tp25\tp50\tp75\tp95")
for g, vs in groups.items():
    don = [v for v in vs if v[0] != "cer"]
    log("%s: %d windows, %d with a donor rank-1 target" % (g, len(vs), len(don)))
    if not don:
        print("%s\t%d\t0\tNA\tNA\tNA\tNA\tNA\tNA" % (g, len(vs)))
        continue
    a = np.array([v[1:] for v in don])
    stats = dict(rank1_jaccard=a[:, 0], rank1_identity=a[:, 1], margin_jaccard=a[:, 0] - a[:, 2], margin_identity=a[:, 1] - a[:, 3])
    for s, x in stats.items():
        print("%s\t%d\t%d\t%s\t" % (g, len(vs), len(don), s) + "\t".join("%.4f" % np.percentile(x, p) for p in (5, 25, 50, 75, 95)))
