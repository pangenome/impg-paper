# one class for every wrong haplotype on a magnet, all programs and tests. A piece is a syncmer or a pair of adjacent syncmers (SYNG), or a node (FastGA, wfmash, COSIGT)
# classes of magsyng.py and maggraph.py (real reads, counterfactual), then: does the magnet beat the true pair also with error-free reads of the person's own two sequences? SYNG: ownsyng.py for the new people. Graph programs: ideal.py for the people of the panel, perfect.py for the new people
# "predicted" = the other people of the region predict the same magnet (loo.py, loog.py), "shuffled" = the same with the ratios of the pieces shuffled
# final.py -> classes.tsv (test, program, class), region.classes.tsv (gene, region, test, program, class), hap.classes.tsv (one row per wrong haplotype)
import csv, collections
from load import *
rows, best = load(); gene = {r: y[0] for t in rows for p in rows[t] for (s, r), y in rows[t][p].items()}; rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
C = ["same score as a right pair, the first name wins", "reads missing on pieces that the magnet lacks", "extra reads, the magnet is over twice the median length", "extra reads, over 5 times the expected on one piece", "extra reads, other", "missing or extra reads, repairing one of them is enough", "missing and extra reads, both must be repaired", "the magnet wins also with error-free reads, person of the panel", "the magnet wins also with error-free reads, new person", "true sequence dropped before the score", "unknown"]
def cls(t, c, long_, own):   # own: does the magnet win with error-free reads?
    if c in ("tie", "no scored difference"): return C[0]
    if c == "true sequence not among the candidates": return C[9]
    if own: return C[8] if t in best else C[7]
    if c.startswith("reads missing"): return C[1]
    if c.startswith("extra reads") or c == "pile-up on the magnet": return C[3] if c.startswith("pile") else C[2] if long_ else C[4]
    return C[5] if c == "either" else C[6] if c.startswith("both") else C[10]
key = lambda x, p=None: (x["test"], p or x["program"], x["region"], x["magnet"], x["person"])
OW = {key(x, "SYNG"): x["class"].startswith("the score prefers") for x in rd("ownsyng.tsv")}; ID = {}; PE = {}; RI = {}; LO = {key(x, "SYNG"): x for x in rd("loo.tsv")}; H = [(key(x, "SYNG"), x["class"], False) for x in rd("magsyng.hap.tsv")]
for f in ("fw", "cos"):
    ID.update({(x["test"], x["program"], x["region"], x["person"]): x["true_pair_over_called_pair"] == "0" for x in rd(f"ideal.{f}.tsv")}); PE.update({key(x): x["true_pair_over_called_pair"] == "0" for x in rd(f"perfect.{f}.tsv")}); RI.update({(x["test"], x["program"], x["region"], x["person"]): x["right_call_with_ideal_reads"] for x in rd(f"ideal.{f}.tsv")}); RI.update({(x["test"], x["program"], x["region"], x["person"]): x["right_call_with_perfect_reads"] for x in rd(f"perfect.{f}.tsv")})
    LO.update({key(x): x for x in rd(f"loog.{f}.tsv")}); L = {(x["test"], x["program"], x["region"], x["magnet"]): float(x["length_over_median"] or 0) for x in rd(f"mg.{f}.mag.tsv")}; H += [(key(x), x["class"], L[key(x)[:4]] > 2) for x in rd(f"mg.{f}.hap.tsv")]
N = collections.defaultdict(lambda: [0, 0, 0, 0]); G = collections.Counter(); miss = collections.Counter(); R1 = collections.Counter(); hf = open("hap.classes.tsv", "w"); print("test", "program", "region", "magnet", "person", "class", sep="\t", file=hf)
for k, c, l in H:
    t, p = k[:2]; own = OW.get(k) if p == "SYNG" else PE.get(k) if t in best else ID.get((t, p, k[2], k[4]))
    if own is None and p != "SYNG" and c != "tie": miss[t, p] += 1
    o = cls(t, c, l, own); x = LO.get(k); v = N[t, p, o]; v[0] += 1; G[gene[k[2]], k[2], t, p, o] += 1; print(*k, o, sep="\t", file=hf); R1[p, o, RI.get((t, p, k[2], k[4]), "not tested")] += p != "SYNG"
    if x and x["others_predict_this_magnet"] != "": v[1] += 1; v[2] += int(x["others_predict_this_magnet"]); v[3] += int(x["shuffled_predict_this_magnet"])
print("wrong haplotypes without the test of error-free reads", dict(miss))
f = open("classes.tsv", "w"); print("program", "test", "class", "wrong_haplotypes_on_magnets", "percent", "tested", "other_people_predict_the_same_magnet", "shuffled_ratios_predict_it", sep="\t", file=f)
for p in PROG[:4]:
    for t in (*SIX, "all"):
        n = lambda c, i=0: sum(x[i] for k, x in N.items() if k[1] == p and t in (k[0], "all") and c in (k[2], "all")); s = sum(n(c) for c in C)
        for c in C:
            if n(c): print(p, t, c, n(c), f"{100 * n(c) / s:.1f}", n(c, 1), n(c, 2), n(c, 3), sep="\t", file=f)
            if n(c) and t == "all": print(f"{p}\t{n(c)} of {s}\t{100 * n(c) / s:.1f}%\t{c}\ttested {n(c, 1)}, predicted by the other people {n(c, 2)}, shuffled {n(c, 3)}")
f = open("region.classes.tsv", "w"); print("gene", "region", "test", "program", "class", "wrong_haplotypes_on_magnets", sep="\t", file=f); [print(*k, n, sep="\t", file=f) for k, n in sorted(G.items(), key=lambda y: (-y[1], y[0])) if n >= 5]
print("graph programs, right call with error-free reads of the person's own two sequences:"); [print(p, o, {"1": "right", "0": "wrong"}.get(x, x), n, sep="\t") for (p, o, x), n in sorted(R1.items()) if n]
