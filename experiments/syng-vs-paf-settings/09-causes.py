"""Why spanning calls (refine off) disagree with the truth, per setting, half and class, on the cer42 haplotypes.
Missed (truth spans, impg does not), from the impg query -o bed intervals of that region and haplotype on the truth contig:
  none: no interval overlaps the truth homolog span; split: two or more intervals overlap it (a gap not bridged);
  short_le50: one interval, missing <= 50 bp of the span; short_gt50: one interval, missing > 50 bp.
Extra (impg spans, truth does not), from the truth row: flank_cov (one contig and strand aligns both flanks but < 0.9 of
one), no_colinear (no contig and strand aligns both flanks in colinear order), long_gap (homolog span > L + 100 kb).
Usage: python3 -I 09-causes.py W SPECIES_TSV OUT_TSV SETTING...
"""
import sys, os
from collections import defaultdict, Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, union, covered

W, species_tsv, out, settings = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
cer = {h for h, s in sp.items() if s == "Saccharomyces cerevisiae" and h != "S288C#0"}
assert len(cer) == 42
reg = {f[0]: f for f in (l.rstrip("\n").split("\t") for l in list(open(f"{W}/regions/regions.tsv"))[1:])}
truth = {}
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "name" and f[1] in cer:
        truth[(f[0], f[1])] = f
hap_of = lambda c: "#".join(c.split("#")[:2])
log(f"start causes: {settings}, {len(truth)} cer42 pairs")
with open(out, "w") as fh:
    fh.write("setting\thalf\tclass\tkind\tcause\tpairs\n")
    for st in settings:
        sup, iv = defaultdict(set), defaultdict(list)
        for l in open(f"{W}/runs/{st}/r0.sup"):
            c, _, _, n = l.rstrip("\n").split("\t")[:4]
            sup[n].add(hap_of(c))
        for l in open(f"{W}/runs/{st}/q.bed"):
            c, a, b, n = l.rstrip("\n").split("\t")[:4]
            iv[(n, c)].append((int(a), int(b)))
        cnt = Counter()
        for (n, h), f in truth.items():
            r = reg[n]
            call, tsp = h in sup[n], f[2] == "1"
            if tsp and not call:
                s, e = int(f[4]), int(f[5])
                hit = [x for x in union(iv.get((n, f[3]), [])) if x[0] < e and s < x[1]] if e > s else \
                      [x for x in union(iv.get((n, f[3]), [])) if x[0] <= s <= x[1]]
                miss = (e - s) - covered(hit, s, e)
                cause = "none" if not hit else "split" if len(hit) > 1 else "short_le50" if miss <= 50 else "short_gt50"
                kind = "missed"
            elif call and not tsp:
                kind = "extra"
                cause = "no_colinear" if f[3] == "-" else "long_gap" if f[15] == "1" else "flank_cov"  # f[15]: spans_gapnone
            else:
                continue
            for cl in ("all", r[1]):
                cnt[(r[3], cl, kind, cause)] += 1
        for k in sorted(cnt):
            fh.write(f"{st}\t" + "\t".join(k) + f"\t{cnt[k]}\n")
        log(f"{st}: {sum(v for k, v in cnt.items() if k[1] == 'all')} disagreeing pairs; tuning all: "
            + ", ".join(f"{k[2]}:{k[3]} {v}" for k, v in sorted(cnt.items()) if k[0] == "tuning" and k[1] == "all"))
log("end causes")
