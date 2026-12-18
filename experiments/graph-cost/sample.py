#!/usr/bin/env python3
"""Runs COMMAND and samples its process tree every second: epoch s, tree RSS KiB, largest process RSS KiB and name,
tree CPU s (utime+stime of live processes plus cutime+cstime of their reaped children). Exits with COMMAND's status.
Usage: sample.py OUT.tsv COMMAND..."""
import os, subprocess, sys, time
out, cmd = sys.argv[1], sys.argv[2:]
tick = os.sysconf('SC_CLK_TCK')
def tree(root):
    kids = {}
    for p in os.listdir('/proc'):
        if p.isdigit():
            try: f = open(f'/proc/{p}/stat').read()
            except OSError: continue
            v = f[f.rindex(')') + 2:].split(); kids.setdefault(int(v[1]), []).append((int(p), f[f.index('(') + 1:f.rindex(')')], v))
    todo, seen = [root], []
    while todo:
        q = todo.pop(); seen.append(q); todo += [k[0] for k in kids.get(q, [])]
    info = {k[0]: k for ks in kids.values() for k in ks}
    return [info[p] for p in seen if p in info]
proc = subprocess.Popen(cmd)
with open(out, 'w') as o:
    o.write('epoch\ttree_rss_kb\tmax_rss_kb\tmax_name\ttree_cpu_s\n')
    while proc.poll() is None:
        rows, now = [], time.time()
        for pid, name, v in tree(proc.pid):
            try: rss = int(next(l.split()[1] for l in open(f'/proc/{pid}/status') if l.startswith('VmRSS:')))
            except (OSError, StopIteration): rss = 0
            rows.append((rss, name, sum(int(x) for x in v[11:15]) / tick))
        if rows:
            m = max(rows)
            o.write(f'{now:.1f}\t{sum(r[0] for r in rows)}\t{m[0]}\t{m[1]}\t{sum(r[2] for r in rows):.1f}\n'); o.flush()
        time.sleep(1)
sys.exit(proc.wait())
