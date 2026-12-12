#!/usr/bin/env python3
"""Per region and haplotype, SYNG homolog intervals against alignment intervals (impg query -o bedpe of each input).
same: a SYNG interval overlapping an alignment interval of the same contig (its bp outside the alignment intervals are "extended bp");
SYNG only: overlapping none, split into "other chromosome" (paralog) and "same chromosome" (tandem or nearby copy, inserted span);
PAF only: an alignment interval no SYNG interval overlaps. The query's own interval in place is skipped.
SYNG-only identity: minimap2 -cx asm20 -N 10000 -p 0 of the interval to its query region (all hits to that region), matches over aligned block bp, and the interval fraction aligned.
Writes OUT/intervals.<ref>.tsv (one row per interval and class) and prints the totals per reference.
Usage: 18-classify.py REGIONS SYNG.bedpe FASTGA.bedpe WFMASH.bedpe FASTA OUT THREADS > SUMMARY"""
import sys, subprocess, os, time
from collections import defaultdict
reg_f, syng_f, fg_f, wf_f, fa, out, threads = sys.argv[1:8]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
chrom = lambda c: c.split("#")[-1].split("_")[0]
hap = lambda c: "#".join(c.split("#")[:2])
regions = {}
for l in open(reg_f):
    c, s, e, n = l.split()[:4]; regions[n] = (c, int(s), int(e))
def load(p):
    d = defaultdict(list); n_self = 0
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        c, s, e, n = f[0], int(f[1]), int(f[2]), f[6]
        q = regions[n]
        if c == q[0] and s < q[2] and q[1] < e:
            n_self += 1; continue
        d[(n, hap(c))].append((c, s, e))
    return d, n_self
syng, ns = load(syng_f); log("SYNG: %d intervals, %d in place skipped" % (sum(map(len, syng.values())), ns))
refs = {}
for name, p in (("fastga", fg_f), ("wfmash", wf_f)):
    refs[name], nr = load(p); log("%s: %d intervals, %d in place skipped" % (name, sum(map(len, refs[name].values())), nr))
ov = lambda a, b: a[0] == b[0] and a[1] < b[2] and b[1] < a[2]
def outside(iv, others):
    s, e = iv[1], iv[2]; cov = sorted((max(s, o[1]), min(e, o[2])) for o in others if ov(iv, o))
    got, reach = 0, s
    for a, b in cov:
        if b > reach: got += b - max(a, reach); reach = b
    return (e - s) - got
rows = {r: [] for r in refs}
for r, ref in refs.items():
    for key in set(syng) | set(ref):
        n, h = key; S = syng.get(key, []); P = ref.get(key, [])
        for iv in S:
            hit = [p for p in P if ov(iv, p)]
            if hit:
                rows[r].append((n, h, "same", iv, outside(iv, hit)))
            else:
                k = "SYNG only, other chromosome" if chrom(iv[0]) != chrom(regions[n][0]) else "SYNG only, same chromosome"
                rows[r].append((n, h, k, iv, 0))
        for p in P:
            if not any(ov(p, iv) for iv in S):
                rows[r].append((n, h, "PAF only", p, 0))
# identity of SYNG-only intervals to their query region (one minimap2 run, all intervals)
only = sorted({(n, iv) for r in rows for (n, h, k, iv, x) in rows[r] if k.startswith("SYNG only")})
ident = {}
if only:
    qa, ta = os.path.join(out, "only.fa"), os.path.join(out, "regions.fa")
    with open(qa, "w") as f:
        for i, (n, iv) in enumerate(only):
            f.write(">%d\n" % i); f.write(subprocess.run(["samtools", "faidx", fa, "%s:%d-%d" % (iv[0], iv[1] + 1, iv[2])], check=True,
                capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "") + "\n")
    with open(ta, "w") as f:
        for n, (c, s, e) in regions.items():
            f.write(">%s\n" % n); f.write(subprocess.run(["samtools", "faidx", fa, "%s:%d-%d" % (c, s + 1, e)], check=True,
                capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "") + "\n")
    paf = subprocess.run(["minimap2", "-t", threads, "-cx", "asm20", "-N", "10000", "-p", "0", ta, qa], check=True, capture_output=True, text=True).stdout
    agg = defaultdict(lambda: [0, 0, 0])
    for l in paf.splitlines():
        f = l.split("\t"); i = int(f[0]); n = only[i][0]
        if f[5] != n: continue
        a = agg[i]; a[0] += int(f[9]); a[1] += int(f[10]); a[2] += int(f[3]) - int(f[2])
    for i, (n, iv) in enumerate(only):
        m, b, q = agg[i] if i in agg else (0, 0, 0)
        ident[(n, iv)] = (m / b if b else 0.0, q / (iv[2] - iv[1]))
    log("minimap2: %d SYNG-only intervals, %d with an alignment to their query region" % (len(only), len(agg)))
print("reference\tclass\tintervals\tbp\textended_bp\tmedian_identity\tmedian_fraction_aligned")
for r in refs:
    with open(os.path.join(out, "intervals.%s.tsv" % r), "w") as f:
        f.write("region\thaplotype\tclass\tcontig\tstart\tend\tbp\textended_bp\tidentity\tfraction_aligned\n")
        for n, h, k, iv, x in sorted(rows[r]):
            i = ident[(n, iv)] if k.startswith("SYNG only") else ("", "")
            f.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%s\t%s\n" % (n, h, k, iv[0], iv[1], iv[2], iv[2] - iv[1], x,
                    ("%.4f" % i[0]) if i[0] != "" else "", ("%.3f" % i[1]) if i[1] != "" else ""))
    for k in ("same", "SYNG only, other chromosome", "SYNG only, same chromosome", "PAF only"):
        sel = [x for x in rows[r] if x[2] == k]
        sel_only = [x for x in sel if k.startswith("SYNG only")]
        ids = sorted(ident[(x[0], x[3])][0] for x in sel_only)
        fr = sorted(ident[(x[0], x[3])][1] for x in sel_only)
        med = lambda v: ("%.4f" % v[len(v) // 2]) if v else "NA"
        print("%s\t%s\t%d\t%d\t%d\t%s\t%s" % (r, k, len(sel), sum(x[3][2] - x[3][1] for x in sel), sum(x[4] for x in sel), med(ids), med(fr)))
