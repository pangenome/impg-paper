#!/usr/bin/env python3
"""Call introgressed segments from impg untangle BEDPE (1 kb windows, all target intervals).
A window is called for donor species X (S. kudriavzevii or S. paradoxus) when its best target (nth.best 1) is a haplotype of X
and its score beats the best S. cerevisiae target score by at least MARGIN (0 when no S. cerevisiae target aligns).
A window is called S. cerevisiae when the best S. cerevisiae score beats the best non-cerevisiae score by at least MARGIN.
Consecutive X windows on one query contig form a segment, bridging ambiguous or unaligned windows up to BRIDGE bp, never a window called
S. cerevisiae or another species. Segments of at least MINLEN bp are kept.
Usage: introgression_call.py UNTANGLE_DIR OUT_DIR MARGIN BRIDGE MINLEN SPECIES_TSV FAI LABEL[,LABEL...] [options]
Options (defaults give the rule above):
  --metric jaccard|identity  score compared with MARGIN: Jaccard (column 7), or the identity (column 11) of the best-Jaccard interval
                             of each target haplotype; the rank-1 target is always the best Jaccard
  --sc-ref best|median|kN    S. cerevisiae reference score in the donor test: the best S. cerevisiae haplotype, the median over every
                             S. cerevisiae target haplotype, or the N-th best (haplotypes without an interval in the window score 0)
  --min-donor jaccard:X|identity:X   a donor window also needs its rank-1 interval to reach X in that metric
  --exclude-clade TSV        (haplotype or strain, clade) lines: ignore target rows of the query strain's other haplotypes and of
                             strains of the same clade (NA: strain only), and re-rank the remaining rows as impg untangle does
The S. cerevisiae call that ends a segment always uses the best S. cerevisiae score.
UNTANGLE_DIR/LABEL/QUERY.bedpe (QUERY = SAMPLE-HAP) for every S. cerevisiae haplotype of SPECIES_TSV (haplotype, species);
every other species is a donor. FAI gives the contig lengths. Copied from experiments/introgression/04-call.py (yeast11)
and generalized to any set of haplotypes, species and alignment sets (yeast235, 2026-12-10)."""
import argparse, collections, os, statistics, sys, time

# ScRAP (O'Donnell 2023) Fig. 4e, read from the image: S. kudriavzevii on AIS HP2 chrVI (whole) and chrVII (right of the breakpoint
# drawn in the window S288C chrVII 22,320-27,840), and on the other AIS haplotype at chrIV left of the breakpoint drawn in S288C chrIV 42,483-47,987.
# Breakpoints at the red/blue colour change, 627-628 pixels per window: chrVII 24,056, chrIV 44,295 (about 9 bp per pixel).
EXPECTED = [("AIS#2#chrVI", None, None), ("AIS#2#chrVII", ("S288C#0#chrVII", 24056), None), ("AIS#1#chrIV", None, ("S288C#0#chrIV", 44295))]
SPECIES, QUERIES, DONORS = {}, [], []  # haplotype -> species code; S. cerevisiae haplotypes; donor species codes
OPT = None  # parsed options


def code(sp):
    """Saccharomyces cerevisiae -> Sc, Saccharomyces kudriavzevii -> Sk, ... (genus and species initials, species 3 letters if needed)."""
    g, s = sp.split()[:2]
    return g[0] + s[0] if s[0] in "ckp" else g[0] + s[:3]


def log(msg):
    print("[%s] %s" % (time.strftime("%F %T %Z"), msg), flush=True)


def hap(name):
    return "#".join(name.split("#")[:2])


def species(name):
    h = hap(name)
    if h not in SPECIES:
        raise SystemExit("unknown haplotype %s in %s" % (h, name))
    return SPECIES[h]


def read_windows(path, query, excluded=frozenset(), sc_targets=()):
    """Per window: best score per species, the rank-1 target, and every S288C#0 interval (to place breakpoints in S288C coordinates).
    The rank-1 target is the BEDPE rank-1 row; when that row is on an excluded haplotype, the rank-1 target is recomputed from the rows
    left (score as printed, then target name, start, end, strand, as impg untangle ranks; impg ranks by the unrounded score, so two
    scores equal in print can be ordered differently). Rows on the query haplotype itself (present when the query was also a target, for self.cov) are
    skipped too. sc_targets: S. cerevisiae target haplotypes, for --sc-ref median and kN."""
    win = collections.OrderedDict()
    rows = skipped = 0
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        rows += 1
        h = hap(f[3])
        if h in excluded or h == query:
            skipped += 1
            continue
        k = (f[0], int(f[1]), int(f[2]))
        w = win.setdefault(k, {"cand": None, "r1row": None, "s288c": [], "hap": {}, "rank1": 0})
        jac, idn = float(f[6]), float(f[10])
        key = (-jac, f[3], int(f[4]), int(f[5]), f[7])
        if w["cand"] is None or key < w["cand"][0]:
            w["cand"] = (key, (f[3], int(f[4]), int(f[5]), jac, idn), f[9])
        if h not in w["hap"] or jac > w["hap"][h][0]:
            w["hap"][h] = (jac, idn)
        w["rank1"] += f[9] == "1"
        if f[9] == "1":
            w["r1row"] = (f[3], int(f[4]), int(f[5]), jac, idn)
        if f[3].startswith("S288C#0#"):
            w["s288c"].append((f[3], int(f[4]), int(f[5]), jac))
    m = 0 if OPT.metric == "jaccard" else 1
    for k, w in win.items():
        _, b, rank = w.pop("cand")
        if w["rank1"] > 1 or (not skipped and w["rank1"] != 1):
            raise SystemExit("%d rank-1 rows for %s in %s" % (w["rank1"], k, path))
        if w["r1row"] is not None:
            if w["r1row"][3] != b[3]:
                raise SystemExit("rank-1 row %s scores %g, below %s at %g, for %s in %s" % (w["r1row"][0], w["r1row"][3], b[0], b[3], k, path))
            b = w["r1row"]
        w["best"] = (b[0], b[1], b[2], b[3 + m])
        w["best_jaccard"], w["best_identity"] = b[3], b[4]
        for s in ["Sc"] + DONORS:
            w[s] = max([v[m] for h, v in w["hap"].items() if SPECIES[h] == s], default=0.0)
        if OPT.sc_ref == "best":
            w["Sc_ref"] = w["Sc"]
        else:
            v = sorted([w["hap"][h][m] if h in w["hap"] else 0.0 for h in sc_targets], reverse=True)
            w["Sc_ref"] = statistics.median(v) if OPT.sc_ref == "median" else (v[int(OPT.sc_ref[1:]) - 1] if len(v) >= int(OPT.sc_ref[1:]) else 0.0)
        del w["hap"], w["rank1"], w["r1row"]
    return win, rows, skipped


def classify(w, margin):
    b = w["best"][0]
    s = species(b)
    other = max(w[d] for d in DONORS)
    if s != "Sc" and w["best"][3] - w["Sc_ref"] >= margin:
        if OPT.min_donor and w["best_" + OPT.min_donor[0]] < OPT.min_donor[1]:
            return "amb"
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
            if c in DONORS:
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
        s["mean_sc"] = sum(w["Sc_ref"] for _, _, w in s["wins"]) / len(s["wins"])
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
    global OPT
    ap = argparse.ArgumentParser(usage=__doc__.split("Usage: ")[1].split("\n")[0])
    for a in ("udir", "odir", "margin", "bridge", "minlen", "species_tsv", "fai", "labels"):
        ap.add_argument(a)
    ap.add_argument("--metric", choices=("jaccard", "identity"), default="jaccard")
    ap.add_argument("--sc-ref", default="best")
    ap.add_argument("--min-donor", default=None)
    ap.add_argument("--exclude-clade", default=None)
    OPT = ap.parse_args()
    if OPT.sc_ref not in ("best", "median") and not (OPT.sc_ref[0] == "k" and OPT.sc_ref[1:].isdigit() and int(OPT.sc_ref[1:]) >= 1):
        raise SystemExit("--sc-ref must be best, median or kN with N >= 1, not %s" % OPT.sc_ref)
    if OPT.min_donor:
        mt, _, x = OPT.min_donor.partition(":")
        if mt not in ("jaccard", "identity") or not x:
            raise SystemExit("--min-donor must be jaccard:X or identity:X, not %s" % OPT.min_donor)
        OPT.min_donor = (mt, float(x))
    udir, odir, margin, bridge, minlen = OPT.udir, OPT.odir, float(OPT.margin), int(OPT.bridge), int(OPT.minlen)
    species_tsv, fai, labels = OPT.species_tsv, OPT.fai, OPT.labels.split(",")
    for line in open(species_tsv):
        h, sp = line.rstrip("\n").split("\t")
        SPECIES[h] = code(sp)
        if SPECIES[h] == "Sc":
            QUERIES.append(h)
        elif SPECIES[h] not in DONORS:
            DONORS.append(SPECIES[h])
    if "Sc" in DONORS or len(set(SPECIES.values())) != len(DONORS) + 1:
        raise SystemExit("species codes collide: %s" % sorted(set(SPECIES.values())))
    os.makedirs(odir, exist_ok=True)
    log("haplotypes %d, S. cerevisiae queries %d, donor species %s, alignment sets %s" % (len(SPECIES), len(QUERIES), DONORS, labels))
    log("start: untangle dir %s, out %s, margin %g, bridge %d bp, minimum segment %d bp, metric %s, S. cerevisiae reference %s, "
        "minimum donor %s, clade file %s" % (udir, odir, margin, bridge, minlen, OPT.metric, OPT.sc_ref, OPT.min_donor, OPT.exclude_clade))
    clade = {}
    if OPT.exclude_clade:
        for line in open(OPT.exclude_clade):
            k, c = line.rstrip("\n").split("\t")
            clade[k] = c
    def strain(h):
        return h.split("#")[0]
    def excluded(q):
        if not OPT.exclude_clade:
            return frozenset()
        if strain(q) not in clade and q not in clade:
            raise SystemExit("no clade for query %s in %s" % (q, OPT.exclude_clade))
        cq = clade.get(q, clade.get(strain(q)))
        return frozenset(h for h in SPECIES if h != q and (strain(h) == strain(q) or (cq != "NA" and clade.get(h, clade.get(strain(h))) == cq)))
    calls, wins = {}, {}
    for a in labels:
        for q in QUERIES:
            path = "%s/%s/untangle/%s.bedpe" % (udir, a, q.replace("#", "-"))
            ex = excluded(q)
            win, rows, skipped = read_windows(path, q, ex, [h for h in QUERIES if h != q and h not in ex])
            if skipped:
                log("%s %s: excluded targets %s and the query itself, %d BEDPE rows skipped" % (a, q, " ".join(sorted(ex)) or "none", skipped))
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
        out.write("aligner\tquery\tsegments\tbp\t" + "\t".join("%s_segments\t%s_bp" % (d, d) for d in DONORS) + "\n")
        top.write("aligner\tquery\trank\tcontig\tstart\tend\tlength\tdonor\tbest_target\tmean_best_score\tmean_best_Sc_score\tS288C_start\tS288C_end\n")
        for (a, q), segs in calls.items():
            f = lambda sp: [s for s in segs if s["sp"] == sp]
            out.write("%s\t%s\t%d\t%d\t" % (a, q, len(segs), sum(s["end"] - s["start"] for s in segs)) +
                      "\t".join("%d\t%d" % (len(f(d)), sum(s["end"] - s["start"] for s in f(d))) for d in DONORS) + "\n")
            for i, s in enumerate(sorted(segs, key=lambda s: s["start"] - s["end"])[:10]):
                top.write("%s\t%s\t%d\t%s\t%d\t%d\t%d\t%s\t%s\t%.3f\t%.3f\t%s\t%s\n" % (
                    a, q, i + 1, s["contig"], s["start"], s["end"], s["end"] - s["start"], s["sp"], s["best_target"], s["mean_best"], s["mean_sc"],
                    s288c_pos(wins[a, q], s["contig"], s["start"]), s288c_pos(wins[a, q], s["contig"], s["end"] - 1)))
    # every alignment set against the first one, per query and donor species
    with open("%s/vs_%s.tsv" % (odir, labels[0]), "w") as out:
        out.write("set\tquery\tdonor\tfirst_bp\tset_bp\tcommon_bp\tonly_first_bp\tonly_set_bp\n")
        for a in labels[1:]:
            for q in QUERIES:
                for sp in DONORS:
                    iv = {b: [(s["contig"], s["start"], s["end"]) for s in calls[b, q] if s["sp"] == sp] for b in (labels[0], a)}
                    fb, wb = (sum(e - s for _, s, e in iv[b]) for b in (labels[0], a))
                    c = overlap(iv[labels[0]], iv[a])
                    out.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\n" % (a, q, sp, fb, wb, c, fb - c, wb - c))
    # positive control: AIS HP2 chrVI and chrVII, AIS HP1 chrIV left end (ScRAP Fig. 4e); every other AIS bp is expected S. cerevisiae
    lens = dict(l.split("\t")[:2] for l in open(fai))
    with open("%s/positive_control.tsv" % odir, "w") as out:
        out.write("aligner\tcontig\tlength\texpected_start\texpected_end\texpected_bp\tcalled_Sk_bp\tcalled_in_expected_bp\tcalled_outside_expected_bp\tfraction_of_expected\tsegments\tfirst_called\tlast_called\tfirst_called_S288C\tlast_called_S288C\n")
        for a in labels:
            for contig, left, right in [e for e in EXPECTED if hap(e[0]) in QUERIES]:
                h = hap(contig)
                L = int(lens[contig])
                # the expected interval is a property of the AIS assembly: lift its S288C breakpoint once, through the first
                # alignment set (all pairs), because a sparse set may not align AIS to S288C directly
                st = query_pos(wins[labels[0], h], contig, *left) if left else 0
                en = query_pos(wins[labels[0], h], contig, *right) if right else L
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
            for h in [h for h in ("AIS#1", "AIS#2") if h in QUERIES]:
                exp = [c for c, _, _ in EXPECTED if hap(c) == h]
                other = [s for s in calls[a, h] if s["contig"] not in exp]
                log("%s %s: %d kept segments (%d bp) outside the expected contigs: %s" % (
                    a, h, len(other), sum(s["end"] - s["start"] for s in other),
                    "; ".join("%s:%d-%d %s" % (s["contig"], s["start"], s["end"], s["sp"]) for s in other) or "none"))
    log("end")


main()
