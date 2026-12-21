#!/usr/bin/env python3
"""Score sub48 SYNG settings against the syng-vs-paf-settings truth (minimap2 asm20, 03-truth.py), as its 05-eval.py (refine off),
plus the rows each setting removes relative to BASE, split by the truth into true homolog rows and false (repeat copy) rows.
Per half (tuning, holdout), haplotype set (all47, cer42, non5) and stratum (all, unique, ty, subtelomere); S288C#0 not scored.
Spanning: impg refine --max-extension 0 --support-output (call) vs truth spans (03-truth.py main label). bp: impg query -o bed vs
truth intervals per region and haplotype. offchr_bp: query bp on contigs of another chromosome than the region's.
Removed row: a BASE q.bed row (region, contig) that no row of the setting overlaps; true when it overlaps a truth interval of
that region and haplotype, else false; removed_*_bp: its bp. Time: wall s and max RSS KiB of query and refine0 (/usr/bin/time).
Usage: python3 -I 04-eval-sub48.py S W SPECIES_TSV OUT_TSV BASE SETTING...   (S: syng-vs-paf-settings work dir; W/s48/runs/SETTING)"""
import sys, os
from collections import defaultdict
S, W, species_tsv, out, base, *settings = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import log, chrom_label, union, overlap_bp
REF = "S288C#0"
log(f"start eval: truth {S}/regions, runs {W}/s48/runs, base {base}, settings {settings}")
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
hapset = {h: ("cer42" if s == "Saccharomyces cerevisiae" else "non5") for h, s in sp.items() if h != REF}
assert sum(v == "cer42" for v in hapset.values()) == 42 and len(hapset) == 47, hapset
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{S}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
hap_of = lambda c: "#".join(c.split("#")[:2])
truth = {}
for l in open(f"{S}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "name": continue
    iv = defaultdict(list)
    if f[-1] != "-":
        for x in f[-1].split(","):
            c, ab = x.rsplit(":", 1); a, b = ab.split("-"); iv[c].append((int(a), int(b)))
    truth[(f[0], f[1])] = (f[2] == "1", {k: union(v) for k, v in iv.items()})
log(f"truth: {len(truth)} pairs, {sum(v[0] for v in truth.values())} spanning, {len(reg)} regions")
def load(st):
    o = f"{W}/s48/runs/{st}"
    assert open(f"{o}.done").read().strip() == "0", f"{st}: not done"
    q = defaultdict(lambda: defaultdict(list))
    for l in open(f"{o}/q.bed"):
        c, a, b, name = l.rstrip("\n").split("\t")[:4]
        if hap_of(c) != REF: q[name][c].append((int(a), int(b)))
    sup = defaultdict(set)
    for l in open(f"{o}/r0.sup"):
        c, a, b, name = l.rstrip("\n").split("\t")[:4]
        if hap_of(c) != REF: sup[name].add(hap_of(c))
    tm = {n: open(f"{o}/{n}.time").read().split("\n")[-2].split("\t") for n in ("query", "refine0")}
    return q, sup, tm
B = load(base)[0]
CNT = ("pairs", "truth_span", "call_span", "tp", "fp", "fn", "truth_bp", "out_bp", "overlap_bp", "offchr_bp",
       "removed_true_rows", "removed_false_rows", "removed_true_bp", "removed_false_bp", "removed_false_offchr_bp")
with open(out, "w") as fh:
    fh.write("setting\thalf\thapset\tstratum\tregions\t" + "\t".join(CNT) + "\tprecision\trecall\tbp_recall\tbp_precision"
             "\tquery_wall_s\tquery_rss_kib\trefine0_wall_s\trefine0_rss_kib\n")
    for st in [base] + settings:
        q, sup, tm = load(st)
        acc = defaultdict(lambda: defaultdict(int)); nreg = defaultdict(set)
        for name, r in reg.items():
            byhap = defaultdict(dict)
            for c, v in q.get(name, {}).items(): byhap[hap_of(c)][c] = union(v)
            bbyhap = defaultdict(dict)
            for c, v in B.get(name, {}).items(): bbyhap[hap_of(c)][c] = v
            for h, hs in hapset.items():
                tspan, tiv = truth[(name, h)]
                call = h in sup.get(name, ())
                oiv = byhap.get(h, {})
                c = {"pairs": 1, "truth_span": tspan, "call_span": call, "tp": tspan and call, "fp": call and not tspan, "fn": tspan and not call,
                     "truth_bp": sum(b - a for v in tiv.values() for a, b in v), "out_bp": sum(b - a for v in oiv.values() for a, b in v),
                     "overlap_bp": sum(overlap_bp(v, tiv[k]) for k, v in oiv.items() if k in tiv),
                     "offchr_bp": sum(b - a for k, v in oiv.items() if chrom_label(k) != chrom_label(r["chrom"]) for a, b in v)}
                for k in CNT[10:]: c[k] = 0
                for ctg, brows in bbyhap.get(h, {}).items():
                    mine = oiv.get(ctg, [])
                    for a, b in brows:
                        if any(x < b and a < y for x, y in mine): continue
                        tr = ctg in tiv and overlap_bp([(a, b)], tiv[ctg]) > 0
                        c["removed_true_rows" if tr else "removed_false_rows"] += 1
                        c["removed_true_bp" if tr else "removed_false_bp"] += b - a
                        if not tr and chrom_label(ctg) != chrom_label(r["chrom"]): c["removed_false_offchr_bp"] += b - a
                for g in (("all47", "all"), ("all47", r["stratum"]), (hs, "all"), (hs, r["stratum"])):
                    key = (r["half"],) + g; nreg[key].add(name)
                    for k, v in c.items(): acc[key][k] += int(v)
        for key in sorted(acc):
            a = acc[key]
            f = lambda x, y: f"{x / y:.4f}" if y else "nan"
            fh.write(f"{st}\t" + "\t".join(key) + f"\t{len(nreg[key])}\t" + "\t".join(str(a[k]) for k in CNT)
                     + f"\t{f(a['tp'], a['call_span'])}\t{f(a['tp'], a['truth_span'])}\t{f(a['overlap_bp'], a['truth_bp'])}\t{f(a['overlap_bp'], a['out_bp'])}"
                     + f"\t{tm['query'][0]}\t{tm['query'][2]}\t{tm['refine0'][0]}\t{tm['refine0'][2]}\n")
        k0 = acc[("tuning", "all47", "all")]
        log(f"{st}: tuning all47: tp {k0['tp']} fp {k0['fp']} fn {k0['fn']} offchr_bp {k0['offchr_bp']} removed true/false rows {k0['removed_true_rows']}/{k0['removed_false_rows']}")
log("end eval")
