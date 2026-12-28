# GCSH: the syncmer that decides every SYNG call. Reads of the person that hold its exact 63 bases: which recruited file, where they are aligned on GRCh38, where their mates are aligned. polya.py TEST JOBS [PEOPLE...]
import sys, gzip, os, subprocess, collections, statistics as st
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-magnets")
from slib import split; from load import load
M = "/moosefs/guarracino/impg-paper"; r = "chr16_81081641_81096825"; c = "chr16"; RC = str.maketrans("ACGTN", "TGCAN"); t = sys.argv[1]
RR = {"cmrg-hgsvc": M + "/genotype-human-cross/cmrg-hgsvc/recruit", "cmrg-new": M + "/genotype-human-new/cmrg-new/recruit"}[t]
LL = {"cmrg-hgsvc": M + "/genotype-human-cross/cmrg-hgsvc/out/tux07/run/syng", "cmrg-new": M + "/genotype-human-new/cmrg-new/out/all/run/syng"}[t]
BB = {"cmrg-hgsvc": M + "/genotype-human-cross/cmrg-hgsvc/reads"}.get(t)
fa = f"{M}/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/bedtools/getfasta/{c}/{r}/{r}.fasta.gz"; S = {}
for l in gzip.open(fa, "rt"):
    if l[0] == ">": n = l[1:].split()[0]; S[n] = []
    else: S[n].append(l.strip().upper())
g = "".join(next(v for k, v in S.items() if k.startswith("grch38#"))); K = g[4521:4584]; KS = {K, K.translate(RC)[::-1]}; assert sorted(collections.Counter(K).items()) == [("A", 62), ("C", 1)]
def one(s):
    cnt = collections.Counter(); names = {}; seen = set()
    for f in open(f"{LL}/{c}/{s}.reads.list"):
        b = os.path.basename(f.strip()); h = None
        for l in gzip.open(f"{RR}/{s}/{b}", "rt"):
            if l[0] == ">": h = l[1:].strip(); continue
            y = l.strip().upper()
            if (h, y) in seen: continue
            seen.add((h, y))
            if any(k in y for k in KS): cnt["other region" if not b.startswith(r) else "this region, " + b.split(".")[1]] += 1; names[h] = 1
    o = collections.Counter(); mq = collections.Counter(); mate = collections.Counter(); chrs = set(); frac = []
    bam = f"{BB}/{s}/realigned.bam" if BB else ""
    if BB and os.path.exists(bam):
        p = subprocess.Popen(["samtools", "view", "-@", "1", "-F", "0x900", bam] + ([f"{c}:81081641-81096825"] if os.path.getsize(bam) > 2e10 else []), stdout=subprocess.PIPE, text=True)   # whole BAM, or only the region for NA24385, whose BAM holds all reads
        for l in p.stdout:
            f = l.split("\t", 10); fl = int(f[1]); h = f[0] + ("/1" if fl & 64 else "/2")
            if h not in names: continue
            x = int(f[3]); inn = f[2] == c and 81081641 <= x <= 81096825; o["aligned here" if inn else "aligned elsewhere" if not fl & 4 else "not aligned"] += 1; mq["MAPQ 0" if int(f[4]) == 0 else "MAPQ over 0"] += 1
            if fl & 8: mate["mate not aligned"] += 1
            elif f[6] in ("=", c) and abs(int(f[7]) - x) < 2000: mate["mate within 2 kb"] += 1
            else: mate["mate elsewhere"] += 1; chrs.add((f[2] if f[6] == "=" else f[6], int(f[7]) // 100000))
        assert p.wait() == 0
    return s, dict(cnt), dict(o), dict(mq), dict(mate), len(chrs)
if __name__ == "__main__":
    rows, best = load(); P = sys.argv[3:] or sorted({s for s, q in rows[t]["SYNG"] if q == r}); out = open(f"polya.{t}.tsv", "w"); print("person", "reads with the syncmer", "from this region", "unmapped", "from other regions", "aligned here", "aligned elsewhere", "MAPQ 0", "mate within 2 kb", "mate elsewhere", "mate not aligned", "distinct 100 kb windows of the mates", sep="\t", file=out); T = collections.Counter(); V = []
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s, a, o, mq, m, k in x.map(one, P):
            n = sum(a.values()); V.append((n, k)); print(s, n, a.get("this region, mapped", 0), a.get("this region, unmapped", 0), a.get("other region", 0), o.get("aligned here", 0), o.get("aligned elsewhere", 0), mq.get("MAPQ 0", 0), m.get("mate within 2 kb", 0), m.get("mate elsewhere", 0), m.get("mate not aligned", 0), k, sep="\t", file=out)
            for d in (a, o, mq, m): T.update(d)
    print(t, "people", len(V), "reads with the syncmer: median", st.median(a for a, _ in V), "range", min(V)[0], max(V)[0], dict(T), "median number of 100 kb windows with the mates", st.median(b for _, b in V))
