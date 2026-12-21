"""Per haplotype view of chosen regions, to check the truth by eye: the minimap2 primary records over the region (S288C#0 range ->
homolog range), the truth label, and the PAF and SYNG spanning calls (refine off) and query intervals of two settings.
Usage: python3 -I 08-eyeball.py W PAF_SETTING SYNG_SETTING OUT_TSV REGION_NAME...
"""
import sys, os
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, read_paf

W, ps, ss, out, names = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
log(f"start eyeball: {names}, PAF {ps}, SYNG {ss}")
reg = {f[0]: (f[4], int(f[5]), int(f[6])) for f in (l.rstrip("\n").split("\t") for l in list(open(f"{W}/regions/regions.tsv"))[1:])}
truth = {}
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] in names:
        truth[(f[0], f[1])] = f
hap_of = lambda c: "#".join(c.split("#")[:2])


def load(st):
    sup, iv = defaultdict(set), defaultdict(list)
    for l in open(f"{W}/runs/{st}/r0.sup"):
        c, _, _, n = l.rstrip("\n").split("\t")[:4]
        if n in names:
            sup[n].add(hap_of(c))
    for l in open(f"{W}/runs/{st}/q.bed"):
        c, a, b, n = l.rstrip("\n").split("\t")[:4]
        if n in names:
            iv[(n, hap_of(c))].append(f"{c.split('#')[-1]}:{a}-{b}")
    return sup, iv


(psup, piv), (ssup, siv) = load(ps), load(ss)
with open(out, "w") as fh:
    fh.write("region\thaplotype\ttruth_spans\ttruth_contig\ttruth_span\tspan_minus_len\tcov_left\tcov_right\tminimap2_primary_records\t"
             f"paf_spans\tpaf_intervals\tsyng_spans\tsyng_intervals\n")
    for h in sorted({k[1] for k in truth}):
        recs = read_paf(f"{W}/truth/{h}.paf")
        for n in names:
            c, s, e = reg[n]
            t = truth[(n, h)]
            mm = [f"{r.qs}-{r.qe}{r.strand}{r.tn.split('#')[-1]}:{r.ts}-{r.te}" for r in recs.get(c, []) if r.qs < e and s < r.qe]
            fh.write(f"{n}\t{h}\t{t[2]}\t{t[3]}\t{t[4]}-{t[5]}\t{t[6]}\t{t[7]}\t{t[8]}\t{','.join(mm) or '-'}\t"
                     f"{int(h in psup[n])}\t{','.join(piv.get((n, h), [])) or '-'}\t{int(h in ssup[n])}\t{','.join(siv.get((n, h), [])) or '-'}\n")
log("end eyeball")
