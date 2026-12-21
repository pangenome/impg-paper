"""Score every finished setting against the truth (03-truth.py), per half, haplotype set, region class and stratum.
Spanning calls: impg refine --support-output haplotypes (refine off: --max-extension 0, the region as given; refine on: the
refined window, scored against the truth of that window). bp metrics (refine off only): impg query -o bed intervals vs truth
intervals, per region and haplotype. Off-chromosome bp: query bp on contigs of another chromosome than the region's.
S288C#0 is not scored. Haplotype sets: cer42 (the 42 other S. cerevisiae), non5 (3 S. paradoxus, 1 S. eubayanus,
1 S. kudriavzevii).
Usage: python3 -I 05-eval.py W SPECIES_TSV OUT_TSV SETTING...   (SETTING = a directory name in W/runs with a done file)
"""
import sys, os
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, chrom_label, union, overlap_bp

W, species_tsv, out, settings = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
REF = "S288C#0"
log(f"start eval: {W}, species {species_tsv}")
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
hapset = {h: ("cer42" if s == "Saccharomyces cerevisiae" else "non5") for h, s in sp.items() if h != REF}
assert sum(v == "cer42" for v in hapset.values()) == 42 and len(hapset) == 47, hapset
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{W}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
hap_of = lambda contig: "#".join(contig.split("#")[:2])


def read_truth(path):
    t = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] == "name":
            continue
        iv = defaultdict(list)
        if f[-1] != "-":
            for x in f[-1].split(","):
                c, ab = x.rsplit(":", 1)
                a, b = ab.split("-")
                iv[c].append((int(a), int(b)))
        t[(f[0], f[1])] = (f[2] == "1", dict(iv))
    return t


def read_support(path):
    s = defaultdict(set)
    for l in open(path):
        c, a, b, name = l.rstrip("\n").split("\t")[:4]
        if hap_of(c) != REF:
            s[name].add(hap_of(c))
    return s


truth0 = read_truth(f"{W}/regions/truth.tsv")
log(f"truth: {len(truth0)} region-haplotype pairs, {sum(v[0] for v in truth0.values())} spanning")
groups = lambda r: [("all", "all"), (r["class"], "all"), ("all", r["stratum"]), (r["class"], r["stratum"])]
CNT = ("pairs", "truth_span", "call_span", "tp", "fp", "fn", "truth_bp", "out_bp", "overlap_bp", "offchr_bp")
with open(out, "w") as fh:
    fh.write("setting\ttool\tgap\td\trefine\thalf\thapset\tclass\tstratum\tregions\t" + "\t".join(CNT)
             + "\tprecision\trecall\tf1\tbp_recall\tbp_precision\n")
    for st in settings:
        o = f"{W}/runs/{st}"
        assert open(f"{o}.done").read().strip() == "0", f"{st}: not done"
        tool = st.split(".")[0]
        gap = st.split(".")[1][1:] if tool == "syng" else "-"
        d = st.split(".")[-1][1:]
        out_iv = defaultdict(lambda: defaultdict(list))
        for l in open(f"{o}/q.bed"):
            c, a, b, name = l.rstrip("\n").split("\t")[:4]
            if hap_of(c) != REF:
                out_iv[(name, hap_of(c))][c].append((int(a), int(b)))
        modes = [("off", f"{o}/r0.sup", truth0)]
        if os.path.exists(f"{o}/r1.truth.tsv"):
            modes.append(("on", f"{o}/r1.sup", read_truth(f"{o}/r1.truth.tsv")))
        else:
            log(f"{st}: refine on not run")
        for mode, sup_path, truth in modes:
            sup = read_support(sup_path)
            acc = defaultdict(lambda: defaultdict(int))
            nreg = defaultdict(set)
            for name, r in reg.items():
                for h, hs in hapset.items():
                    tspan, tiv = truth[(name, h)]
                    call = h in sup.get(name, ())
                    c = {"pairs": 1, "truth_span": tspan, "call_span": call, "tp": tspan and call, "fp": call and not tspan,
                         "fn": tspan and not call}
                    if mode == "off":
                        oiv = {k: union(v) for k, v in out_iv.get((name, h), {}).items()}
                        c["truth_bp"] = sum(b - a for v in tiv.values() for a, b in v)
                        c["out_bp"] = sum(b - a for v in oiv.values() for a, b in v)
                        c["overlap_bp"] = sum(overlap_bp(v, union(tiv[k])) for k, v in oiv.items() if k in tiv)
                        c["offchr_bp"] = sum(b - a for k, v in oiv.items() if chrom_label(k) != chrom_label(r["chrom"]) for a, b in v)
                    for g in groups(r):
                        key = (r["half"], hs) + g
                        nreg[key].add(name)
                        for k, v in c.items():
                            acc[key][k] += int(v)
            for key in sorted(acc):
                a = acc[key]
                p = a["tp"] / a["call_span"] if a["call_span"] else float("nan")
                rc = a["tp"] / a["truth_span"] if a["truth_span"] else float("nan")
                f1 = 2 * a["tp"] / (a["call_span"] + a["truth_span"]) if a["call_span"] + a["truth_span"] else float("nan")
                bpr = a["overlap_bp"] / a["truth_bp"] if mode == "off" and a["truth_bp"] else float("nan")
                bpp = a["overlap_bp"] / a["out_bp"] if mode == "off" and a["out_bp"] else float("nan")
                fh.write(f"{st}\t{tool}\t{gap}\t{d}\t{mode}\t" + "\t".join(key) + f"\t{len(nreg[key])}\t"
                         + "\t".join(str(a[k]) if (mode == "off" or k not in CNT[6:]) else "NA" for k in CNT)
                         + f"\t{p:.4f}\t{rc:.4f}\t{f1:.4f}\t{bpr:.4f}\t{bpp:.4f}\n")
            k0 = ("tuning", "cer42", "all", "all")
            log(f"{st} refine {mode}: tuning cer42 all: tp {acc[k0]['tp']} fp {acc[k0]['fp']} fn {acc[k0]['fn']}")
log("end eval")
