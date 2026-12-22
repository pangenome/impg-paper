"""Split the output of each human setting by an independent homology check (04-offtarget-align.sh), per stratum and multi-copy region.
Hits of identity >= 0.9 of an off-target piece on its own region: PARALOG when the piece has >= 500 aligned region bp outside UCSC rmsk
repeats (the hit itself >= 50), else REPEAT (only interspersed or simple repeats align). out_bp = PAF bp + paralog bp + repeat bp + bridge bp, where
bridge = output outside every hit (sequence that -d 10k merges between hits, or without alignment). paralog_recall = share of the PARALOG bp of ab kept.
rows_*: output intervals that touch no PAF interval, by the best class they overlap. Usage: python3 -I 05-human-split.py HUMAN_DIR CH_DIR OUT SETTING..."""
import sys, os
from collections import defaultdict as D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from split05 import log, union, ov, hits
H, CH, out, *settings = sys.argv[1:]
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{CH}/regions/regions.tsv")]
reg = {r[0]: r for r in rows}
P, R = hits(H, CH)
def read(p):
    d = D(list)
    for l in open(p):
        c, a, b, n = l.split("\t")[:4]
        if not c.startswith("grch38#1#"): d[(n, c)].append((int(a), int(b)))
    return {k: union(v) for k, v in d.items()}
T = read(f"{CH}/runs/paf/q.bed")
half = lambda n: "odd" if int(reg[n][1][3:]) % 2 else "even"   # filter rule chosen on odd chromosomes, even = holdout
gr = lambda n: ("all", half(n), reg[n][4]) + ((n.split("_mc_")[1],) if "_mc_" in n else ())
Pt = D(int)
for (n, c), v in P.items():
    for g in gr(n): Pt[g] += sum(b - a for a, b in v)
C = ("out_bp", "paf_bp", "paralog_bp", "repeat_bp", "bridge_bp", "rows_paf", "rows_paralog", "rows_repeat", "rows_none")
with open(out, "w") as o:
    o.write("setting\tstratum\t" + "\t".join(C) + "\tsupported_precision\tparalog_recall\n")
    for s in settings:
        assert open(f"{H}/runs/{s}.done").read().strip() == "0", s
        A = D(lambda: D(int))
        for (n, c), v in read(f"{H}/runs/{s}/q.bed").items():
            t, p, r = T.get((n, c), []), P.get((n, c), []), R.get((n, c), [])
            x = {"out_bp": sum(b - a for a, b in v), "paf_bp": ov(v, t), "paralog_bp": ov(v, p)}
            x["repeat_bp"] = ov(v, union(list(r) + list(p))) - x["paralog_bp"]
            x["bridge_bp"] = x["out_bp"] - x["paf_bp"] - x["paralog_bp"] - x["repeat_bp"]
            for a, b in v:
                k = "rows_paf" if ov([[a, b]], t) else "rows_paralog" if ov([[a, b]], p) else "rows_repeat" if ov([[a, b]], r) else "rows_none"
                x[k] = x.get(k, 0) + 1
            for g in gr(n):
                for k, y in x.items(): A[g][k] += y
        for g in ["all", "odd", "even", "cmrg_nonsd", "cmrg_sd", "multicopy"] + [n.split("_mc_")[1] for n in reg if "_mc_" in n]:
            a = A[g]
            o.write(f"{s}\t{g}\t" + "\t".join(str(a[k]) for k in C) + f"\t{(a['paf_bp'] + a['paralog_bp']) / max(a['out_bp'], 1):.4f}\t{a['paralog_bp'] / max(Pt[g], 1):.4f}\n")
        log(f"{s} done")
