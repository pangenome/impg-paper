"""Pick the best setting per tool on the tuning half and report it on the holdout half.
Score (fixed before the results): F1 of spanning calls, tuning half, cer42 haplotypes, all regions pooled. Ties (F1 within
0.0005 of the best) go to refine off, then to the smallest -d, then to the smallest chain gap.
Agreement at the two best settings: per region and haplotype, the SYNG and PAF spanning calls (refine as selected), and the
bp Jaccard of their query intervals (refine off), per half.
Also the agreement at the paper settings given as PAF_SETTING SYNG_SETTING (refine off).
Usage: python3 -I 07-select.py W METRICS_TSV SPECIES_TSV OUT_PREFIX PAF_SETTING SYNG_SETTING
(writes OUT_PREFIX.best.tsv, OUT_PREFIX.agree.tsv)
"""
import sys, os
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, union, overlap_bp

W, met, species_tsv, out, paper_paf, paper_syng = sys.argv[1:7]
REF, TIE = "S288C#0", 0.0005
kb = lambda x: 0 if x == "-" else int(x[:-1]) * 1000 if x.endswith("k") else int(x)
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(met)]
rows = [dict(zip(hdr, r)) for r in rows]
log(f"start select: {len(rows)} metric rows from {met}")
best = {}
for tool in ("paf", "syng"):
    cand = [r for r in rows if r["tool"] == tool and r["half"] == "tuning" and r["hapset"] == "cer42" and r["class"] == "all" and r["stratum"] == "all"]
    top = max(float(r["f1"]) for r in cand)
    near = [r for r in cand if float(r["f1"]) >= top - TIE]
    b = min(near, key=lambda r: (r["refine"] != "off", kb(r["d"]), kb(r["gap"])))
    best[tool] = b
    log(f"{tool}: {len(cand)} settings, best F1 {top}, {len(near)} within {TIE}, picked {b['setting']} refine {b['refine']} F1 {b['f1']}")
with open(out + ".best.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for tool, b in best.items():
        for r in rows:
            if r["setting"] == b["setting"] and r["refine"] == b["refine"]:
                fh.write("\t".join(r[k] for k in hdr) + "\n")
# agreement
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
haps = {h: ("cer42" if s == "Saccharomyces cerevisiae" else "non5") for h, s in sp.items() if h != REF}
reg = {}
for l in list(open(f"{W}/regions/regions.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    reg[f[0]] = f[3]
hap_of = lambda c: "#".join(c.split("#")[:2])


def calls(b):
    sup = defaultdict(set)
    for l in open(f"{W}/runs/{b['setting']}/{'r0' if b['refine'] == 'off' else 'r1'}.sup"):
        c, _, _, name = l.rstrip("\n").split("\t")[:4]
        sup[name].add(hap_of(c))
    iv = defaultdict(lambda: defaultdict(list))
    for l in open(f"{W}/runs/{b['setting']}/q.bed"):
        c, x, y, name = l.rstrip("\n").split("\t")[:4]
        iv[(name, hap_of(c))][c].append((int(x), int(y)))
    return sup, iv


def agree(bp, bs, fh):
    (sp_p, iv_p), (sp_s, iv_s) = calls(bp), calls(bs)
    acc = defaultdict(lambda: defaultdict(int))
    for name, half in reg.items():
        for h, hs in haps.items():
            a, b = h in sp_p.get(name, ()), h in sp_s.get(name, ())
            k = (half, hs)
            acc[k]["pairs"] += 1; acc[k]["both"] += a and b; acc[k]["paf_only"] += a and not b; acc[k]["syng_only"] += b and not a
            acc[k]["neither"] += not a and not b
            pa = {c: union(v) for c, v in iv_p.get((name, h), {}).items()}
            sy = {c: union(v) for c, v in iv_s.get((name, h), {}).items()}
            inter = sum(overlap_bp(v, sy[c]) for c, v in pa.items() if c in sy)
            acc[k]["inter_bp"] += inter
            acc[k]["union_bp"] += sum(y - x for v in pa.values() for x, y in v) + sum(y - x for v in sy.values() for x, y in v) - inter
    for k in sorted(acc):
        a = acc[k]
        fh.write(f"{bp['setting']} refine {bp['refine']}\t{bs['setting']} refine {bs['refine']}\t{k[0]}\t{k[1]}\t"
                 f"{a['pairs']}\t{a['both']}\t{a['paf_only']}\t{a['syng_only']}\t{a['neither']}\t{(a['both'] + a['neither']) / a['pairs']:.4f}\t"
                 f"{a['inter_bp']}\t{a['union_bp']}\t{a['inter_bp'] / a['union_bp']:.4f}\n")
        log(f"agreement {bp['setting']} vs {bs['setting']} {k}: {dict(a)}")


with open(out + ".agree.tsv", "w") as fh:
    fh.write("paf_setting\tsyng_setting\thalf\thapset\tpairs\tboth_span\tpaf_only\tsyng_only\tneither\tcall_agreement\tinter_bp\tunion_bp\tbp_jaccard\n")
    agree(best["paf"], best["syng"], fh)
    agree({"setting": paper_paf, "refine": "off"}, {"setting": paper_syng, "refine": "off"}, fh)
log("end select")
