#!/usr/bin/env python3
"""Call introgressed segments from impg untangle BEDPE (1 kb windows, all target intervals).
A window is called for donor species X (S. kudriavzevii or S. paradoxus) when its best target (nth.best 1) is a haplotype of X
and its score beats the best S. cerevisiae target score by at least MARGIN (0 when no S. cerevisiae target aligns).
A window is called S. cerevisiae when the best S. cerevisiae score beats the best non-cerevisiae score by at least MARGIN.
Consecutive X windows on one query contig form a segment, bridging ambiguous or unaligned windows up to BRIDGE bp, never a window called
S. cerevisiae or another species. Segments of at least MINLEN bp are kept.
Usage: 04-call.py UNTANGLE_DIR OUT_DIR MARGIN BRIDGE MINLEN"""
import collections, os, sys, time

# ScRAP (O'Donnell 2023) Fig. 4e, read from the image: S. kudriavzevii on AIS HP2 chrVI (whole) and chrVII (right of the breakpoint
# drawn in the window S288C chrVII 22,320-27,840), and on the other AIS haplotype at chrIV left of the breakpoint drawn in S288C chrIV 42,483-47,987.
# Breakpoints at the red/blue colour change, 627-628 pixels per window: chrVII 24,056, chrIV 44,295 (about 9 bp per pixel).
EXPECTED = [("AIS#2#chrVI", None, None), ("AIS#2#chrVII", ("S288C#0#chrVII", 24056), None), ("AIS#1#chrIV", None, ("S288C#0#chrIV", 44295))]
SPECIES = {"S288C": "Sc", "ABA": "Sc", "AIC": "Sc", "CIH": "Sc", "AIS": "Sc",
           "CR85": "Sk", "IFO1802": "Sk", "ZP591": "Sk", "CBS432": "Sp", "YPS138": "Sp"}
QUERIES = ["S288C#0", "ABA#0", "AIC#0", "CIH#1", "AIS#1", "AIS#2"]


def log(msg):
    print("[%s] %s" % (time.strftime("%F %T %Z"), msg), flush=True)


def hap(name):
    return "#".join(name.split("#")[:2])


def species(name):
    s = name.split("#")[0]
    if s not in SPECIES:
        raise SystemExit("unknown haplotype prefix in %s" % name)
    return SPECIES[s]


def read_windows(path):
    """Per window: best score per species, the rank-1 target, and every S288C#0 interval (to place breakpoints in S288C coordinates)."""
    win = collections.OrderedDict()
    rows = 0
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        rows += 1
        k = (f[0], int(f[1]), int(f[2]))
        w = win.setdefault(k, {"Sc": 0.0, "Sk": 0.0, "Sp": 0.0, "best": None, "s288c": []})
        s, sc = species(f[3]), float(f[6])
        w[s] = max(w[s], sc)
        if f[9] == "1":
            if w["best"] is not None:
                raise SystemExit("two rank-1 rows for %s in %s" % (k, path))
            w["best"] = (f[3], int(f[4]), int(f[5]), sc)
        if f[3].startswith("S288C#0#"):
            w["s288c"].append((f[3], int(f[4]), int(f[5]), sc))
    for k, w in win.items():
        if w["best"] is None:
            raise SystemExit("no rank-1 row for %s in %s" % (k, path))
    return win, rows


def classify(w, margin):
    b = w["best"][0]
    s = species(b)
    other = max(w["Sk"], w["Sp"])
    if s != "Sc" and w["best"][3] - w["Sc"] >= margin:
        return s
    if w["Sc"] - other >= margin:
        return "Sc"
    return "amb"


def segments(win, margin, bridge):
    segs, cls = [], collections.Counter()
    bycontig = collections.defaultdict(list)
    for k, w in win.items():
        bycontig[k[0]].append((k[1], k[2], w))
    for contig, ws in bycontig.items():
        ws.sort(key=lambda x: x[0])
        cur = None
        for st, en, w in ws:
            c = classify(w, margin)
            cls[c] += 1
            if c in ("Sk", "Sp"):
                if cur and cur["sp"] == c and st - cur["end"] <= bridge:
                    cur["end"] = en
                    cur["wins"].append((st, en, w))
                else:
                    if cur:
                        segs.append(cur)
                    cur = {"contig": contig, "start": st, "end": en, "sp": c, "wins": [(st, en, w)]}
            elif c == "Sc" and cur:
                segs.append(cur)
                cur = None
            elif c == "amb" and cur and st - cur["end"] > bridge:
                segs.append(cur)
                cur = None
        if cur:
            segs.append(cur)
    for s in segs:
        bp = collections.Counter()
        for st, en, w in s["wins"]:
            bp[hap(w["best"][0])] += en - st
        s["best_target"], s["best_target_bp"] = bp.most_common(1)[0]
        s["called_bp"] = sum(en - st for st, en, w in s["wins"])
        s["mean_best"] = sum(w["best"][3] for _, _, w in s["wins"]) / len(s["wins"])
        s["mean_sc"] = sum(w["Sc"] for _, _, w in s["wins"]) / len(s["wins"])
    return segs, cls


def s288c_pos(win, contig, pos):
    """S288C#0 coordinate of a query position, by linear interpolation inside the best S288C interval of the window that holds it."""
    for (c, st, en), w in win.items():
        if c == contig and st <= pos < en and w["s288c"]:
            name, rs, re_, sc = max(w["s288c"], key=lambda x: x[3])
            return "%s:%d" % (name, rs + round((pos - st) / (en - st) * (re_ - rs)))
    return "NA"


def query_pos(win, contig, ref, pos):
    """Query coordinate homologous to S288C position ref:pos, from the best interval on ref of each window of the query contig."""
    for (c, st, en), w in win.items():
        if c != contig:
            continue
        for name, rs, re_, sc in sorted(w["s288c"], key=lambda x: -x[3])[:1]:
            if name == ref and rs <= pos < re_:
                return st + round((pos - rs) / (re_ - rs) * (en - st))
    raise SystemExit("no window of %s has a best S288C interval holding %s:%d" % (contig, ref, pos))


def overlap(a, b):
    """Total bp of intersection of two interval lists [(contig, start, end)] (each list non-overlapping per contig)."""
    tot = 0
    bc = collections.defaultdict(list)
    for c, s, e in b:
        bc[c].append((s, e))
    for c, s, e in a:
        for s2, e2 in bc[c]:
            tot += max(0, min(e, e2) - max(s, s2))
    return tot


def main():
    udir, odir, margin, bridge, minlen = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    os.makedirs(odir, exist_ok=True)
    log("start: untangle dir %s, out %s, margin %g, bridge %d bp, minimum segment %d bp" % (udir, odir, margin, bridge, minlen))
    calls, wins = {}, {}
    for a in ("fastga", "wfmash"):
        for q in QUERIES:
            path = "%s/%s/%s.bedpe" % (udir, a, q.replace("#", "-"))
            win, rows = read_windows(path)
            segs, cls = segments(win, margin, bridge)
            kept = [s for s in segs if s["end"] - s["start"] >= minlen]
            log("%s %s: %d BEDPE rows, %d windows with a target (%s); %d segments, %d kept >= %d bp (%d bp), %d dropped shorter (%d bp)" % (
                a, q, rows, len(win), ", ".join("%s %d" % kv for kv in sorted(cls.items())), len(segs), len(kept), minlen,
                sum(s["end"] - s["start"] for s in kept), len(segs) - len(kept), sum(s["end"] - s["start"] for s in segs if s not in kept)))
            calls[a, q], wins[a, q] = kept, win
            with open("%s/segments.%s.%s.tsv" % (odir, a, q.replace("#", "-")), "w") as out:
                out.write("query\tstart\tend\tlength\tdonor\tbest_target\tbest_target_bp\tcalled_bp\twindows\tmean_best_score\tmean_best_Sc_score\tkept\n")
                for s in segs:
                    out.write("%s\t%d\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%s\n" % (
                        s["contig"], s["start"], s["end"], s["end"] - s["start"], s["sp"], s["best_target"], s["best_target_bp"],
                        s["called_bp"], len(s["wins"]), s["mean_best"], s["mean_sc"], "yes" if s in kept else "no"))
    # per-haplotype summary and the 10 largest calls
    with open("%s/summary.tsv" % odir, "w") as out, open("%s/top10.tsv" % odir, "w") as top:
        out.write("aligner\tquery\tsegments\tbp\tSk_segments\tSk_bp\tSp_segments\tSp_bp\n")
        top.write("aligner\tquery\trank\tcontig\tstart\tend\tlength\tdonor\tbest_target\tmean_best_score\tmean_best_Sc_score\tS288C_start\tS288C_end\n")
        for (a, q), segs in calls.items():
            f = lambda sp: [s for s in segs if s["sp"] == sp]
            out.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\n" % (a, q, len(segs), sum(s["end"] - s["start"] for s in segs),
                      len(f("Sk")), sum(s["end"] - s["start"] for s in f("Sk")), len(f("Sp")), sum(s["end"] - s["start"] for s in f("Sp"))))
            for i, s in enumerate(sorted(segs, key=lambda s: s["start"] - s["end"])[:10]):
                top.write("%s\t%s\t%d\t%s\t%d\t%d\t%d\t%s\t%s\t%.3f\t%.3f\t%s\t%s\n" % (
                    a, q, i + 1, s["contig"], s["start"], s["end"], s["end"] - s["start"], s["sp"], s["best_target"], s["mean_best"], s["mean_sc"],
                    s288c_pos(wins[a, q], s["contig"], s["start"]), s288c_pos(wins[a, q], s["contig"], s["end"] - 1)))
    # FastGA vs wfmash, per query and donor species
    with open("%s/fastga_vs_wfmash.tsv" % odir, "w") as out:
        out.write("query\tdonor\tfastga_bp\twfmash_bp\tcommon_bp\tonly_fastga_bp\tonly_wfmash_bp\n")
        for q in QUERIES:
            for sp in ("Sk", "Sp"):
                iv = {a: [(s["contig"], s["start"], s["end"]) for s in calls[a, q] if s["sp"] == sp] for a in ("fastga", "wfmash")}
                fb, wb = (sum(e - s for _, s, e in iv[a]) for a in ("fastga", "wfmash"))
                c = overlap(iv["fastga"], iv["wfmash"])
                out.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\n" % (q, sp, fb, wb, c, fb - c, wb - c))
    # positive control: AIS HP2 chrVI and chrVII, AIS HP1 chrIV left end (ScRAP Fig. 4e); every other AIS bp is expected S. cerevisiae
    lens = dict(l.split("\t")[:2] for l in open(os.path.join(udir, "..", "input", "yeast11.fa.fai")))
    with open("%s/positive_control.tsv" % odir, "w") as out:
        out.write("aligner\tcontig\tlength\texpected_start\texpected_end\texpected_bp\tcalled_Sk_bp\tcalled_in_expected_bp\tcalled_outside_expected_bp\tfraction_of_expected\tsegments\tfirst_called\tlast_called\tfirst_called_S288C\tlast_called_S288C\n")
        for a in ("fastga", "wfmash"):
            for contig, left, right in EXPECTED:
                h = hap(contig)
                L = int(lens[contig])
                st = query_pos(wins[a, h], contig, *left) if left else 0
                en = query_pos(wins[a, h], contig, *right) if right else L
                segs = [s for s in calls[a, h] if s["contig"] == contig and s["sp"] == "Sk"]
                iv = [(contig, s["start"], s["end"]) for s in segs]
                called = sum(e - b for _, b, e in iv)
                inside = overlap(iv, [(contig, st, en)])
                out.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%d\t%s\t%s\t%s\t%s\n" % (
                    a, contig, L, st, en, en - st, called, inside, called - inside, inside / (en - st), len(segs),
                    min(s["start"] for s in segs) if segs else "NA", max(s["end"] for s in segs) if segs else "NA",
                    s288c_pos(wins[a, h], contig, min(s["start"] for s in segs)) if segs else "NA",
                    s288c_pos(wins[a, h], contig, max(s["end"] for s in segs) - 1) if segs else "NA"))
                log("%s positive control %s: expected [%d, %d) %d bp, called Sk %d bp, %d inside (%.4f), %d outside, %d segments" % (
                    a, contig, st, en, en - st, called, inside, inside / (en - st), called - inside, len(segs)))
            for h in ("AIS#1", "AIS#2"):
                exp = [c for c, _, _ in EXPECTED if hap(c) == h]
                other = [s for s in calls[a, h] if s["contig"] not in exp]
                log("%s %s: %d kept segments (%d bp) outside the expected contigs: %s" % (
                    a, h, len(other), sum(s["end"] - s["start"] for s in other),
                    "; ".join("%s:%d-%d %s" % (s["contig"], s["start"], s["end"], s["sp"]) for s in other) or "none"))
    log("end")


main()
