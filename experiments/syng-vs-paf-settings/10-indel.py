"""Spanning recall (refine off, cer42) by the truth homolog length minus the region length (span_minus_len), the size of the
insertion (> 0) or deletion (< 0) the tool must bridge, per setting and half.
Usage: python3 -I 10-indel.py W SPECIES_TSV OUT_TSV SETTING...
"""
import sys, os
from collections import defaultdict, Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log

W, species_tsv, out, settings = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
BINS = ((-10**9, -20000, "del>20k"), (-20000, -5000, "del5-20k"), (-5000, -1000, "del1-5k"), (-1000, 1001, "indel<=1k"),
        (1001, 5001, "ins1-5k"), (5001, 20001, "ins5-20k"), (20001, 10**9, "ins>20k"))
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
cer = {h for h, s in sp.items() if s == "Saccharomyces cerevisiae" and h != "S288C#0"}
half = {f[0]: f[3] for f in (l.rstrip("\n").split("\t") for l in list(open(f"{W}/regions/regions.tsv"))[1:])}
pairs = []
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "name" and f[1] in cer and f[2] == "1":
        d = int(f[6])
        pairs.append((f[0], f[1], next(b for lo, hi, b in BINS if lo <= d < hi)))
log(f"start indel: {len(pairs)} spanning cer42 pairs, bins {Counter((half[n], b) for n, _, b in pairs)}")
with open(out, "w") as fh:
    fh.write("setting\thalf\tbin\ttruth_span\tcalled\trecall\n")
    for st in settings:
        sup = defaultdict(set)
        for l in open(f"{W}/runs/{st}/r0.sup"):
            c, _, _, n = l.rstrip("\n").split("\t")[:4]
            sup[n].add("#".join(c.split("#")[:2]))
        n_, k_ = Counter(), Counter()
        for n, h, b in pairs:
            n_[(half[n], b)] += 1; k_[(half[n], b)] += h in sup[n]
        for hf in ("tuning", "holdout"):
            for _, _, b in BINS:
                fh.write(f"{st}\t{hf}\t{b}\t{n_[(hf, b)]}\t{k_[(hf, b)]}\t{k_[(hf, b)] / n_[(hf, b)] if n_[(hf, b)] else float('nan'):.4f}\n")
        log(f"{st}: tuning ins5-20k {k_[('tuning', 'ins5-20k')]}/{n_[('tuning', 'ins5-20k')]}, ins>20k {k_[('tuning', 'ins>20k')]}/{n_[('tuning', 'ins>20k')]}")
log("end indel")
