#!/usr/bin/env python3
"""Agreement between aligner settings on where S288C#0 bases land in each target haplotype.
Usage: 07-agree.py W OUT_TSV LABEL...   (W/filt/LABEL/all.paf, sweepga-filtered)
Every 1 kb of S288C#0 (query positions multiple of 1000 inside a = or X CIGAR run) is lifted to (target sequence, target position)
by every record that covers it. For settings A and B and each haplotype: points_A = sampled points A aligns;
covered_by_B = of those, points B also aligns anywhere; agree = points where B places it on the same target sequence within 1 kb of A
(any record pair). agree_frac = agree / points_A. same_chr_frac_A = points A places on the chromosome with the query's name."""
import sys, re, collections, datetime, itertools
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
W, out = sys.argv[1:3]; labels = sys.argv[3:]
STEP, TOL = 1000, 1000
hap = lambda s: "#".join(s.split("#")[:2]); chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
def lift(paf):
    P = collections.defaultdict(list)  # (hap, qname, qpos) -> [(tname, tpos)]
    for l in open(paf):
        f = l.rstrip("\n").split("\t"); qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8]); fw = f[4] == "+"
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:")); q = qs; t = ts if fw else te; h = hap(f[5])
        for n, o in re.findall(r"(\d+)([=XID])", cg):
            n = int(n)
            if o in "=X":
                k = -(-q // STEP) * STEP
                while k < q + n:
                    P[h, f[0], k].append((f[5], t + (k - q) if fw else t - (k - q) - 1)); k += STEP
                q += n; t = t + n if fw else t - n
            elif o == "I": q += n
            else: t = t + n if fw else t - n
        if q != qe or t != (te if fw else ts): sys.exit(f"{paf}: CIGAR does not span the record {f[0]}:{qs}-{qe}")
    return P
L = {}
for lab in labels: L[lab] = lift(f"{W}/filt/{lab}/all.paf"); log(f"{lab}: {len(L[lab])} sampled points")
HAPS = ("CR85#0", "IFO1802#0", "ZP591#0", "CBS432#0")
o = open(out, "w"); o.write("A\tB\thaplotype\tpoints_A\tsame_chr_frac_A\tcovered_by_B\tagree\tagree_frac\n")
for a, b in itertools.permutations(labels, 2):
    for h in HAPS:
        pa = {k: v for k, v in L[a].items() if k[0] == h}; n = len(pa); cov = agr = same = 0
        for k, v in pa.items():
            same += any(chrom(t) == chrom(k[1]) for t, _ in v)
            w = L[b].get(k)
            if not w: continue
            cov += 1; agr += any(t1 == t2 and abs(p1 - p2) <= TOL for t1, p1 in v for t2, p2 in w)
        row = f"{a}\t{b}\t{h}\t{n}\t{same / max(n, 1):.4f}\t{cov}\t{agr}\t{agr / max(n, 1):.4f}"; o.write(row + "\n"); log(row)
log("done")
