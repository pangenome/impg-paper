#!/usr/bin/env python3
"""Summaries for 13-rdna.sh. Usage: 13-rdna.py OUTDIR YEAST12_UNTANGLE_DIR YEAST12_FASTGA_PAF SPECIES_TSV
copies.tsv: per contig with rDNA, the span, unit hits >= 8 kb (near-full copies), all unit-aligned bp and the mean identity.
ais_windows.tsv: per 1 kb window of the AIS rDNA spans, best identity to the R64 rDNA (two copies) and to each S. kudriavzevii rDNA, and the closer species.
untangle.tsv: what yeast12 untangle (FastGA PAF) reports in the AIS rDNA spans: windows with rows, rank-1 species, Jaccard.
paf.tsv: bp of each AIS rDNA span covered by yeast12 FastGA PAF records, per species of the other sequence."""
import collections, sys, time

def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), flush=True)

def hap(n):
    return "#".join(n.split("#")[:2])

def union_bp(iv):
    tot, cur = 0, None
    for s, e in sorted(iv):
        if cur and s <= cur[1]:
            cur[1] = max(cur[1], e)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [s, e]
    return tot + (cur[1] - cur[0] if cur else 0)

o, udir, paf, sp_tsv = sys.argv[1:5]
SP = dict(l.rstrip("\n").split("\t") for l in open(sp_tsv))
short = lambda h: {"Saccharomyces cerevisiae": "Sc", "Saccharomyces kudriavzevii": "Sk", "Saccharomyces paradoxus": "Sp"}.get(SP[h], "other")
spans = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(o + "/rdna.span.bed")]
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(o + "/haps.fa.fai")}
# 1. copies
hits = collections.defaultdict(list)
for l in open(o + "/unit.vs_haps.paf"):
    f = l.split("\t")
    hits[f[5]].append((int(f[7]), int(f[8]), int(f[9]), int(f[10])))
with open(o + "/copies.tsv", "w") as out:
    out.write("haplotype\tcontig\tcontig_bp\tspan_start\tspan_end\tspan_bp\tunit_hits_ge8kb\tunit_hits_ge1kb\tunit_aligned_bp\tmean_identity_ge1kb\n")
    for h in ("S288C#0", "AIS#1", "AIS#2", "CR85#0", "IFO1802#0", "ZP591#0", "CBS432#0"):
        cs = [c for c in lens if hap(c) == h and c.split("#")[2].startswith("chrXII")]
        for c in sorted(set(cs) | {s[0] for s in spans if hap(s[0]) == h}):
            hs = [x for x in hits[c] if x[3] >= 1000]
            full = [x for x in hs if x[3] >= 8000]
            sp = [s for s in spans if s[0] == c]
            for s in (sp or [(c, -1, -1)]):
                inside = [x for x in hs if s[1] <= x[0] and x[1] <= s[2]] if s[1] >= 0 else []
                out.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n" % (
                    h, c, lens[c], s[1], s[2], max(0, s[2] - s[1]), sum(1 for x in inside if x[3] >= 8000), len(inside),
                    union_bp([(x[0], x[1]) for x in inside]),
                    "%.4f" % (sum(x[2] / x[3] for x in inside) / len(inside)) if inside else "NA"))
                log("%s %s (%d bp): rDNA span %d-%d (%d bp), unit hits >= 8 kb %d, >= 1 kb %d, unit-aligned %d bp" % (
                    h, c, lens[c], s[1], s[2], max(0, s[2] - s[1]), sum(1 for x in inside if x[3] >= 8000), len(inside),
                    union_bp([(x[0], x[1]) for x in inside])))
# 2. AIS windows: closer to S288C or S. kudriavzevii rDNA
best = collections.defaultdict(dict)
for l in open(o + "/ais.windows.vs_ref.paf"):
    f = l.split("\t")
    src = hap(f[5].split(":")[0])
    idn = int(f[9]) / int(f[10])
    if int(f[3]) - int(f[2]) >= 500:
        best[f[0]][src] = max(best[f[0]].get(src, 0.0), idn)
cls = collections.Counter()
with open(o + "/ais_windows.tsv", "w") as out:
    refs = ["R64#0", "CR85#0", "IFO1802#0", "ZP591#0", "CBS432#0"]
    out.write("window\t" + "\t".join("identity_" + r for r in refs) + "\tbest_Sk_minus_R64\tcloser\n")
    for l in open(o + "/ais.windows.bed"):
        c, s, e = l.split()
        w = "%s:%d-%s" % (c, int(s) + 1, e)
        b = best.get(w, {})
        sk = max([b.get(r, 0.0) for r in refs[1:4]])
        sc = b.get("R64#0", 0.0)
        d = sk - sc
        k = "none" if not b else ("Sk" if d >= 0.02 else ("Sc" if d <= -0.02 else "tie"))
        cls[hap(c), k] += 1
        out.write(w + "\t" + "\t".join("%.4f" % b[r] if r in b else "NA" for r in refs) + "\t%.4f\t%s\n" % (d, k))
for k, v in sorted(cls.items()):
    log("AIS rDNA 1 kb windows %s closer to %s (identity difference >= 0.02): %d" % (k[0], k[1], v))
# 3. untangle in the AIS spans
win = collections.defaultdict(list)
for h in ("AIS-1", "AIS-2"):
    for l in open("%s/%s.bedpe" % (udir, h)):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        win[f[0], int(f[1])].append((hap(f[3]), float(f[6]), int(f[9])))
with open(o + "/untangle.tsv", "w") as out:
    out.write("contig\tspan_start\tspan_end\twindows_in_span\twindows_with_rows\trank1_Sc\trank1_Sk\trank1_Sp\tmean_rank1_jaccard\twindows_with_any_Sk_target\tmax_Sk_jaccard\trank1_targets\n")
    for c, s, e in spans:
        if not c.startswith("AIS#"):
            continue
        ws = [k for k in win if k[0] == c and s <= k[1] < e]
        r1 = [next(x for x in win[k] if x[2] == 1) for k in ws]
        cnt = collections.Counter(short(x[0]) for x in r1)
        sk = [max(x[1] for x in win[k] if short(x[0]) == "Sk") for k in ws if any(short(x[0]) == "Sk" for x in win[k])]
        tg = collections.Counter(x[0] for x in r1)
        out.write("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%s\t%s\n" % (
            c, s, e, (e - s + 999) // 1000, len(ws), cnt["Sc"], cnt["Sk"], cnt["Sp"],
            "%.3f" % (sum(x[1] for x in r1) / len(r1)) if r1 else "NA", len(sk), "%.3f" % max(sk) if sk else "NA",
            ",".join("%s:%d" % kv for kv in tg.most_common())))
        log("untangle %s rDNA %d-%d: %d of %d windows have rows; rank-1 Sc %d, Sk %d, Sp %d; windows with any Sk target %d (max Jaccard %s); rank-1 targets %s" % (
            c, s, e, len(ws), (e - s + 999) // 1000, cnt["Sc"], cnt["Sk"], cnt["Sp"], len(sk), "%.3f" % max(sk) if sk else "NA",
            ",".join("%s:%d" % kv for kv in tg.most_common())))
# 4. yeast12 FastGA PAF coverage of the AIS spans
cov = collections.defaultdict(list)
n = 0
for l in open(paf):
    f = l.split("\t", 9)
    for a, b in ((0, 5), (5, 0)):
        c = f[a]
        if not c.startswith("AIS#"):
            continue
        s0, e0 = (int(f[2]), int(f[3])) if a == 0 else (int(f[7]), int(f[8]))
        for sc, ss, se in spans:
            if sc == c and s0 < se and e0 > ss:
                cov[c, ss, short(hap(f[b]))].append((max(s0, ss), min(e0, se)))
                n += 1
log("yeast12 FastGA PAF: %d record ends overlap the AIS rDNA spans" % n)
with open(o + "/paf.tsv", "w") as out:
    out.write("contig\tspan_start\tspan_end\tspan_bp\tother_species\trecords\tcovered_bp\tfraction\n")
    for c, s, e in spans:
        if not c.startswith("AIS#"):
            continue
        for sp in ("Sc", "Sk", "Sp"):
            iv = cov[c, s, sp]
            b = union_bp(iv)
            out.write("%s\t%d\t%d\t%d\t%s\t%d\t%d\t%.3f\n" % (c, s, e, e - s, sp, len(iv), b, b / (e - s)))
            log("PAF %s rDNA %d-%d (%d bp): %d records with %s cover %d bp (%.3f)" % (c, s, e, e - s, len(iv), sp, b, b / (e - s)))
log("end")
