#!/usr/bin/env python3
"""AIS truth (README "Confirmed truth", Part 1): lift the ScRAP Fig. 4e breakpoint windows (S288C chrIV 42,483-47,987, S. kudriavzevii
on the left, AIS#1; chrVII 22,320-27,840, S. kudriavzevii on the right, AIS#2) from R64 and from S288C#0 onto AIS through minimap2 -cx asm20
PAFs (cg tag). Each window end goes through the primary record that covers it; an end in a gap between records goes outward, the window
start to the last aligned base before it and the window end to the first aligned base after it, so the zone only widens (error if there
is no such base). The breakpoint zone is the union of the lifted windows of both references. Writes the truth regions (contig, start, end, donor, source) and the zones (contig, start, end, zone).
Usage: 56-ais-truth.py AIS_FAI OUT_TRUTH OUT_ZONES PAF...   (PAF names: <ref>.<chr>.paf)"""
import re, sys, time
FAI, OT, OZ = sys.argv[1:4]; PAFS = sys.argv[4:]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
WIN = {"chrIV": ("AIS#1#chrIV", 42483, 47987, "left"), "chrVII": ("AIS#2#chrVII", 22320, 27840, "right")}

def lift(recs, pos):
    """0-based reference position -> 0-based AIS position through the primary record whose query span covers it."""
    for f in recs:
        qs, qe = int(f[2]), int(f[3])
        if not (qs <= pos < qe):
            continue
        cg = [t[5:] for t in f[12:] if t.startswith("cg:Z:")][0]
        q, t = qs, 0
        for n, op in re.findall(r"(\d+)([MIDNX=])", cg):
            n = int(n)
            if op in "M=X":
                if q + n > pos:
                    t += pos - q; break
                q += n; t += n
            elif op == "I":  # insertion in the query (reference here) relative to the target (AIS)
                if q + n > pos:
                    break
                q += n
            else:
                t += n
        return int(f[7]) + t if f[4] == "+" else int(f[8]) - 1 - t
    return None


def lift_out(recs, pos, side):
    """lift(), or for a position in a gap the nearest aligned base outward: before it for a window start, after it for a window end."""
    x = lift(recs, pos)
    if x is not None:
        return x, "covered"
    if side == "start":
        e = max((int(f[3]) for f in recs if int(f[3]) <= pos), default=None)
        if e is None:
            raise SystemExit("no aligned base before %d" % pos)
        return lift(recs, e - 1), "gap, last aligned base %d" % e
    s = min((int(f[2]) for f in recs if int(f[2]) > pos), default=None)
    if s is None:
        raise SystemExit("no aligned base after %d" % pos)
    return lift(recs, s), "gap, first aligned base %d" % (s + 1)

zones = {}
for p in PAFS:
    ref, chrom = p.split("/")[-1].split(".")[:2]
    c, a, b, side = WIN[chrom]
    recs = [l.rstrip("\n").split("\t") for l in open(p)]
    recs = [f for f in recs if f[5] == c and "tp:A:P" in f[12:]]
    log("%s %s: %d primary records on %s, strands %s" % (ref, chrom, len(recs), c, "".join(sorted({f[4] for f in recs}))))
    (x, hx), (y, hy) = lift_out(recs, a - 1, "start"), lift_out(recs, b - 1, "end")  # Fig. 4e coordinates read as 1-based
    if x > y:
        raise SystemExit("%s %s: window lifts in reverse order %d > %d" % (ref, chrom, x, y))
    log("%s %s %d-%d -> %s %d-%d (start: %s; end: %s)" % (ref, chrom, a, b, c, x, y + 1, hx, hy))
    z = zones.setdefault(c, [x, y + 1, side]); z[0] = min(z[0], x); z[1] = max(z[1], y + 1)
with open(OZ, "w") as oz, open(OT, "w") as ot:
    ot.write("contig\tstart\tend\tdonor\tsource\n"); oz.write("contig\tstart\tend\tzone\n")
    ot.write("AIS#2#chrVI\t0\t%d\tSk\tScRAP text and Fig. 4e, whole chromosome\n" % lens["AIS#2#chrVI"])
    for c, (x, y, side) in sorted(zones.items()):
        oz.write("%s\t%d\t%d\tbreakpoint window, ScRAP Fig. 4e, lifted from R64 and S288C#0\n" % (c, x, y))
        a, b = (0, x) if side == "left" else (y, lens[c])
        ot.write("%s\t%d\t%d\tSk\tScRAP Fig. 4e, %s of the breakpoint window\n" % (c, a, b, side))
        log("%s: zone %d-%d, truth %d-%d (%d bp)" % (c, x, y, a, b, b - a))
