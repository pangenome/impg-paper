#!/usr/bin/env python3
"""Runs the commands of stdin (one per line: GB, tab, command), one CPU each, in the order of the list as far as the memory allows. Usage: sched.py CPUS GB"""
import os, subprocess, sys, time
CPUS, GB = int(sys.argv[1]), float(sys.argv[2]); jobs = [(float(g), c) for g, c in (l.rstrip("\n").split("\t") for l in sys.stdin)]
run, used, failed, n, t0 = {}, 0, 0, len(jobs), time.time(); log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True); log(f"{n} commands, {CPUS} CPUs, {GB} GB")
while jobs or run:
    while len(run) < CPUS and (j := next((j for j in jobs if used + j[0] <= GB), None)):
        jobs.remove(j); used += j[0]; x = subprocess.Popen(j[1], shell=True); run[x.pid] = (x, *j)
    if not run: raise SystemExit(f"no command fits in {GB} GB: {jobs[0]}")
    pid, st = os.waitpid(-1, 0); _, m, c = run.pop(pid); used -= m; failed += st != 0; k = n - len(jobs) - len(run)
    if st or k % 100 == 0: log(f"{k} of {n} done in {(time.time() - t0) / 60:.0f} min, {failed} failed, {len(run)} running, {used:.0f} GB reserved, last: {c}, status {st}")
log(f"end: {n} commands, {failed} failed"); sys.exit(failed > 0)
