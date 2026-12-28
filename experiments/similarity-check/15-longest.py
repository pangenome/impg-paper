#!/usr/bin/env python3
"""Effect of the longest homolog, the first sequence that impg gives to SPOA, on every region where impg loses shared sequence: a pair whose Jaccard
similarity from exact runs of 20 bp or more is more than 0.1 below the one of ksw2. run: the alignment of impg without the longest homolog, and as a
control without the shortest one (never the one of S288C), one CPU each, within a CPU and a memory budget. join: those pairs before and after.
Usage: 15-longest.py run WORKDIR SCRATCH CPUS GB, or 15-longest.py join WORKDIR SCRATCH; join writes WORKDIR/tables/b.longest.tsv and b.longest.summary.tsv"""
import collections, os, subprocess, sys, time, numpy as np
mode, W, L = sys.argv[1:4]; X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]
regions = [l.split() for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; R = c("region").astype(int); O = f"{L}/longest"; N = collections.defaultdict(dict)
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); N[r][int(i)] = n
bp = c("len_i") + c("len_j"); jac = lambda m, b: m / (b - m); best = jac(c("af_run20"), bp); before = jac(c("msa_run20"), bp); low = best - before > .1
size = lambda n: -int.__sub__(*map(int, n.rsplit(":", 1)[1].split("-"))); chrom = lambda n: n.rsplit(":", 1)[0]
def drop(t):  # the homolog that each run leaves out
    z = sorted(N[regions[t][3]].values(), key=lambda n: (-size(n), n)); return {"longest": z[0], "shortest": next(n for n in reversed(z) if chrom(n) not in (chrom(z[0]), regions[t][0]))}
def maf(p):
    D = {}
    for s in (l.split() for l in open(p) if l.startswith("s ")): a, n, z = int(s[2]), int(s[3]), int(s[5]); b = a if s[4] == "+" else z - a - n; D[f"{s[1]}:{b}-{b + n}"] = np.frombuffer(s[6].encode(), np.uint8)
    return D
def run20(a, b):
    k = (a != 45) | (b != 45); e = np.diff(np.r_[0, (a[k] == b[k]).astype(int), 0]); d = np.flatnonzero(e); n = d[1::2] - d[::2]; return int(n[n >= 20].sum())
if mode == "run":
    env = dict(l.split("=", 1) for l in os.popen(f"bash -c 'source {W}/scripts/config.sh; echo IMPG=$IMPG; echo PAF=$PAF; echo IDX=$IDX; echo FA=$FA; echo D=$D'").read().splitlines()); CPUS, GB = int(sys.argv[4]), float(sys.argv[5])
    peak = {v[0]: int(v[6]) * 1.024e-6 for v in (l.split("\t") for l in open(f"{W}/runs.tsv")) if v[1] == "maf"}; jobs, run, used, failed = [], {}, 0, 0
    for t in np.unique(R[low]):
        r, a, b, g = regions[t]
        for k, n in drop(t).items(): open(f"{O}/{g}.{k}.list", "w").write("\n".join(sorted({chrom(x) for x in N[g].values()} - {chrom(n)})) + "\n"); jobs.append((peak[g] * 1.05, f"{O}/{g}.{k}", f"{r}:{a}-{b}"))
    jobs.sort(reverse=True); n0 = len(jobs); t0 = time.time(); log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True); log(f"{low.sum()} pairs in {n0 // 2} regions, {n0} runs")
    while jobs or run:
        while len(run) < CPUS and (fit := [j for j in jobs if used + j[0] + 3 * (CPUS - len(run) - 1) * (len(run) > 0) <= GB]):
            jobs.remove(fit[0]); m, o, r = fit[0]; used += m
            x = subprocess.Popen([env["IMPG"], "query", "-a", env["PAF"], "-i", env["IDX"], "--sequence-files", env["FA"], "-r", r, "-d", env["D"], "-t", "1", "-o", "maf", "--force-large-region", "--subset-sequence-list", f"{o}.list"], stdout=open(f"{o}.maf", "w"), stderr=open(f"{o}.log", "w")); run[x.pid] = x, m, o
        pid, st = os.waitpid(-1, 0); x, m, o = run.pop(pid); used -= m; failed += st != 0; k = n0 - len(jobs) - len(run)
        if st or k % 50 == 0: log(f"{k} of {n0} done in {(time.time() - t0) / 60:.0f} min, {failed} failed, {len(run)} running, {used:.0f} GB reserved, last {o} status {st}")
    sys.exit(failed > 0)
P = collections.defaultdict(list); H = "region run removed length longest_of_the_others pairs pairs_with_it tested it_is_the_region_itself after_above_0.1 after_above_0.01 median_before median_after".split()
with open(f"{W}/tables/b.longest.tsv", "w") as f:
    print(*H, sep="\t", file=f)
    for t in np.unique(R[low]):
        g = regions[t][3]; ix = np.flatnonzero((R == t) & low); M = maf(f"{L}/impg/{g}/maf"); name = lambda p: (N[g][int(X[p, C["i"]])], N[g][int(X[p, C["j"]])])
        if any(run20(*(M[x] for x in name(p))) != X[p, C["msa_run20"]] for p in ix): raise SystemExit(f"{g}: exact runs differ from pairs.cpp")
        for k, n in drop(t).items():
            V = maf(f"{O}/{g}.{k}.maf"); gone = {x for x in N[g].values() if chrom(x) == chrom(n)}; kept = n == f"{regions[t][0]}:{regions[t][1]}-{regions[t][2]}"  # impg always keeps the region itself, then there is no test
            if set(V) != set(N[g].values()) - gone | ({n} if kept else set()): raise SystemExit(f"{g} {k}: other sequences {sorted(set(V) ^ (set(N[g].values()) - gone))[:3]}")
            D = [(best[p] - before[p], best[p] - jac(run20(*(V[x] for x in name(p))), bp[p])) for p in ix if not kept and not gone & set(name(p))]; P["windows" if t > 4 else "genes", k] += D; A = np.array(D).reshape(-1, 2)
            print(g, k, n, size(n), max(size(x) for x in V if x != n), len(ix), 0 if kept else len(ix) - len(D), len(D), int(kept), int((A[:, 1] > .1).sum()), int((A[:, 1] > .01).sum()), *(f"{np.median(A[:, i]):.6f}" if D else "NA" for i in (0, 1)), sep="\t", file=f)
with open(f"{W}/tables/b.longest.summary.tsv", "w") as f:
    print("regions", "removed", "regions_tested", "pairs", "run", "median_below_ksw2", "above_0.01", "above_0.05", "above_0.1", sep="\t", file=f); n = np.unique(R[low])
    for (s, k), v in P.items():
        for m, z in zip(("before", "after"), np.array(v).T): print(s, k, int(((n > 4) == (s == "windows")).sum()), len(z), m, f"{np.median(z):.6f}", *(int((z > u).sum()) for u in (.01, .05, .1)), sep="\t", file=f)
