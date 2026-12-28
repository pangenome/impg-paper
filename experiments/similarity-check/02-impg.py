#!/usr/bin/env python3
"""Runs every impg command on every region, one single-threaded process per region and command, within a CPU and a memory budget.
Memory of a POA: the peak of an earlier process on the same region, or (second longest sequence) x (2 x longest + 8 kb nodes) x 5 matrices
x 4 bytes. A large process starts only when the other free CPUs keep 4.5 GB each. Processes with exit 0 in runs.tsv are not run again.
Usage: 02-impg.py WORKDIR SCRATCH CPUS GB; output in SCRATCH/impg/REGION/, one row per process in WORKDIR/runs.tsv"""
import collections, os, subprocess, sys, time
W, L, CPUS, GB = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
env = dict(l.split("=", 1) for l in os.popen(f"bash -c 'source {W}/scripts/config.sh; echo IMPG=$IMPG; echo PAF=$PAF; echo IDX=$IDX; echo FA=$FA; echo D=$D'").read().splitlines())
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
poa, hap = ["--gfa-engine", "poa"], ["--delim", "#", "--delim-pos", "2"]
CMD = {"hap": ["similarity", *poa, *hap], "maf": ["query", "-o", "maf", "--force-large-region"], "gfa": ["query", "-o", "gfa", *poa, "--deterministic", "--force-large-region"],
       "pca10": ["similarity", *poa, *hap, "--pca", "--pca-components", "10"], "ind": ["similarity", *poa], "fasta": ["query", "-o", "fasta", "--reverse-complement"],
       "dist": ["similarity", *poa, *hap, "--distances"], "pca": ["similarity", *poa, *hap, "--pca"]}
H = "region\tcommand\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb"; R = f"{W}/runs.tsv"; old = [l.split("\t") for l in open(R)][1:] if os.path.exists(R) else []
done = {(v[0], v[1]) for v in old if v[2] == "0"}; peak = {v[0]: int(v[6]) * 1024 / 1e9 for v in old if v[2] == "0" and v[1] != "fasta"}; est, todo = {}, []
for s in ("genes", "windows"):
    size, copies = collections.defaultdict(list), collections.Counter()
    for l in open(f"{W}/bed/{s}.d25k.bed"):
        f = l.split("\t"); size[f[3]].append(int(f[2]) - int(f[1])); copies[f[3], "#".join(f[0].split("#")[:2])] += 1
    many = {k[0] for k, v in copies.items() if v > 1}
    for l in open(f"{W}/bed/{s}.bed"):
        c, a, b, n = l.split(); z = sorted(size[n], reverse=True) + [0]; est[n] = z[1] * (2 * z[0] + 8000) * 20 / 1e9 + 0.2
        for p in CMD:  # genes first, and last the rows without groups where every haplotype has one sequence
            if (s == "genes" or p not in ("dist", "pca")) and (n, p) not in done: todo.append((0 if s == "genes" else 1 + (p == "ind" and n not in many), n, p, f"{c}:{a}-{b}"))
mem = lambda j: 0.2 if j[2] == "fasta" else peak[j[1]] * 1.02 if j[1] in peak else est[j[1]]
log(f"{len(todo)} processes, {len(done)} done before, {CPUS} CPUs, {GB} GB"); out = open(R, "a")
if not old: print(H, file=out, flush=True)
run, used, failed, n0, t0 = {}, 0.0, 0, len(todo), time.time()
def pick():
    free = GB - used - (CPUS - len(run) - 1) * 4.5; top = min(j[0] for j in todo); a = [j for j in todo if j[0] == top]; fit = [j for j in a if mem(j) <= free]
    if fit: return max(fit, key=mem)
    fit = [j for j in todo if used + mem(j) <= GB]; return min(fit, key=mem) if fit else a[0] if not run else None
while todo or run:
    while len(run) < CPUS and todo and (j := pick()):
        todo.remove(j); _, n, p, r = j; m = mem(j); o = f"{L}/impg/{n}"; os.makedirs(o, exist_ok=True)
        c = [env["IMPG"], CMD[p][0], "-a", env["PAF"], "-i", env["IDX"], "--sequence-files", env["FA"], "-r", r, "-d", env["D"], "-t", "1", *CMD[p][1:]]
        if p == "gfa": c += ["-O", f"{o}/graph"]
        x = subprocess.Popen(c, stdout=open(f"{o}/{p}", "w"), stderr=open(f"{o}/{p}.log", "w"), env={**os.environ, "TMPDIR": f"{L}/tmp"}); run[x.pid] = (time.time(), m, n, p, x); used += m  # x stays, or Python collects its exit status first
    pid, st, ru = os.wait4(-1, 0); t, m, n, p, _ = run.pop(pid); used -= m; rc = os.waitstatus_to_exitcode(st); failed += rc != 0
    if p != "fasta" and rc == 0: peak[n] = max(peak.get(n, 0), ru.ru_maxrss * 1024 / 1e9)
    print(n, p, rc, f"{time.time() - t:.2f}", f"{ru.ru_utime:.2f}", f"{ru.ru_stime:.2f}", ru.ru_maxrss, sep="\t", file=out, flush=True); k = n0 - len(todo) - len(run)
    if rc or k % 50 == 0: log(f"{k} of {n0} done in {(time.time() - t0) / 60:.0f} min, {failed} failed, {len(run)} running, {used:.0f} GB reserved; last {n} {p} exit {rc}")
log(f"end: {n0} processes, {failed} failed"); sys.exit(failed > 0)
