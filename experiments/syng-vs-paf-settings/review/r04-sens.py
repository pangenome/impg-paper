"""How much the -d 10k vs 40k conclusion moves with each truth choice and with the tuning/holdout split.
Per truth variant (truthv/*.tsv) and PAF setting (refine off, the support of impg refine --max-extension 0, cer42):
tp, fp, fn, F1 per half, and recall of insertions 5-20 kb and > 20 kb (bins as 10-indel.py, by the variant's span_minus_len).
Then per split (odd/even chromosomes as the experiment, chrI-VIII vs IX-XVI, two seeded random region halves) the PAF setting
the experiment's tie rule picks (tuning F1 within TIE of the best, then smallest -d) for TIE 0, 0.0001, 0.0005, 0.001.
Usage: python3 -I r04-sens.py W R SPECIES_TSV OUT_PREFIX VARIANT...
"""
import sys, random, time
from collections import defaultdict, Counter
W, R, species, out, variants = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
D = ["1k", "2k", "5k", "10k", "15k", "20k", "25k", "30k", "40k", "50k"]
kb = lambda d: int(d[:-1]) * 1000
cer = {l.split("\t")[0] for l in open(species) if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
assert len(cer) == 42
reg = {}
for l in list(open(f"{W}/regions/regions.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    reg[f[0]] = (f[3], f[4].split("#")[-1])
ODD = {"chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV"}
FIRST = {"chrI", "chrII", "chrIII", "chrIV", "chrV", "chrVI", "chrVII", "chrVIII"}
names = sorted(reg)
splits = {"odd_even": {n: "tuning" if reg[n][1] in ODD else "holdout" for n in names},
          "I-VIII_vs_IX-XVI": {n: "tuning" if reg[n][1] in FIRST else "holdout" for n in names}}
for seed in (1, 2):
    rng = random.Random(seed)
    splits[f"random_regions_seed{seed}"] = {n: rng.choice(("tuning", "holdout")) for n in names}
assert all(splits["odd_even"][n] == reg[n][0] for n in names), "odd_even split differs from regions.tsv"
sup = {}
for d in D:
    s = defaultdict(set)
    for l in open(f"{W}/runs/paf.d{d}/r0.sup"):
        c, _, _, n = l.rstrip("\n").split("\t")[:4]
        s[n].add("#".join(c.split("#")[:2]))
    sup[d] = s
log(f"read support of {len(D)} PAF settings")
binof = lambda x: "NA" if x == "NA" else "ins5-20k" if 5001 <= int(x) < 20001 else "ins>20k" if int(x) >= 20001 else "other"
with open(out + ".metrics.tsv", "w") as fm, open(out + ".pick.tsv", "w") as fp:
    fm.write("variant\tsplit\thalf\td\ttruth_span\ttp\tfp\tfn\tf1\tins5_20k\tins_gt20k\n")
    fp.write("variant\tsplit\ttie\tpicked_d\ttuning_f1_best\ttuning_f1_d10k\ttuning_f1_d40k\n")
    for v in variants:
        T = []
        for l in list(open(f"{R}/truthv/{v}.tsv"))[1:]:
            n, h, sp, sml = l.rstrip("\n").split("\t")
            if h in cer:
                T.append((n, h, sp == "1", binof(sml) if sp == "1" else "-"))
        log(f"{v}: {len(T)} cer42 pairs, {sum(t[2] for t in T)} spanning")
        for sname, half in splits.items():
            f1 = {}
            for d in D:
                a = defaultdict(Counter)
                for n, h, tsp, b in T:
                    call = h in sup[d][n]
                    k = a[half[n]]
                    k["truth"] += tsp; k["tp"] += tsp and call; k["fp"] += call and not tsp; k["fn"] += tsp and not call
                    k[b + "_n"] += tsp; k[b + "_k"] += tsp and call
                for hf in ("tuning", "holdout"):
                    k = a[hf]
                    f1[(hf, d)] = 2 * k["tp"] / (2 * k["tp"] + k["fp"] + k["fn"])
                    if sname == "odd_even" or d in ("10k", "40k"):
                        fm.write(f"{v}\t{sname}\t{hf}\t{d}\t{k['truth']}\t{k['tp']}\t{k['fp']}\t{k['fn']}\t{f1[(hf, d)]:.4f}\t"
                                 f"{k['ins5-20k_k']}/{k['ins5-20k_n']}\t{k['ins>20k_k']}/{k['ins>20k_n']}\n")
            top = max(f1[("tuning", d)] for d in D)
            for tie in (0, 0.0001, 0.0005, 0.001):
                pick = min((d for d in D if f1[("tuning", d)] >= top - tie - 1e-12), key=kb)
                fp.write(f"{v}\t{sname}\t{tie}\t{pick}\t{top:.5f}\t{f1[('tuning', '10k')]:.5f}\t{f1[('tuning', '40k')]:.5f}\n")
        log(f"{v}: done")
log("end sens")
