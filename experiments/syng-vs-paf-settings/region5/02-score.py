"""Per region and -d: spanning haplotypes (truth, called, tp, fp) and bp of the query intervals against the truth intervals.
S288C#0 is not scored. Usage: python3 -I 02-score.py SCRIPTS_DIR R SPECIES_TSV"""
import sys
from collections import defaultdict
sys.path.insert(0, sys.argv[1])
from svp import union, overlap_bp
R, sp = sys.argv[2], dict(l.rstrip("\n").split("\t")[:2] for l in open(sys.argv[3]))
hap = lambda c: "#".join(c.split("#")[:2])
truth = {}
for l in list(open(f"{R}/truth.tsv"))[1:]:
    f = l.rstrip("\n").split("\t"); iv = defaultdict(list)
    for x in f[-1].split(",") if f[-1] != "-" else []:
        c, ab = x.rsplit(":", 1); a, b = ab.split("-"); iv[c].append((int(a), int(b)))
    truth[f[0], f[1]] = (f[2] == "1", iv)
print("region\thapset\td\ttruth_span\tcalled\ttp\tfp\ttruth_bp\tout_bp\toverlap_bp\tbp_recall\tbp_precision\tintervals")
for hs in ("cer42", "non5"):
    for name in sorted({k[0] for k in truth}):
        for d in ("10k", "15k", "20k", "25k", "30k", "40k"):
            out, sup, n = defaultdict(lambda: defaultdict(list)), set(), 0
            for l in open(f"{R}/runs/{d}.bed"):
                c, a, b, r = l.rstrip("\n").split("\t")[:4]
                if r == name: out[hap(c)][c].append((int(a), int(b)))
            for l in open(f"{R}/runs/{d}.sup"):
                c, a, b, r = l.rstrip("\n").split("\t")[:4]
                if r == name: sup.add(hap(c))
            T = C = tp = tb = ob = ov = 0
            for h, s in sp.items():
                if h == "S288C#0" or (s == "Saccharomyces cerevisiae") != (hs == "cer42"): continue
                t, iv = truth[name, h]; T += t; C += h in sup; tp += t and h in sup; n += sum(map(len, out[h].values()))
                tb += sum(b - a for v in iv.values() for a, b in union(v)); ob += sum(b - a for v in out[h].values() for a, b in union(v))
                ov += sum(overlap_bp(union(v), union(iv.get(c, []))) for c, v in out[h].items())
            print(name, hs, d, T, C, tp, C - tp, tb, ob, ov, f"{ov / tb:.4f}" if tb else "nan", f"{ov / ob:.4f}" if ob else "nan", n, sep="\t")
