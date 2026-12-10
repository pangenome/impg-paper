#!/usr/bin/env python3
"""Run a command with stdout/stderr to files and append 'label<TAB>exit<TAB>wall_s<TAB>user_s<TAB>sys_s<TAB>max_rss_kb' to STATS. Exit with the command's code.
Usage: timed.py STATS LABEL OUT ERR CMD..."""
import sys, os, time, subprocess
stats, label, out, err, cmd = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
t0 = time.time()
with open(out, "wb") as o, open(err, "wb") as e:
    p = subprocess.Popen(cmd, stdout=o, stderr=e)
    _, status, ru = os.wait4(p.pid, 0)
wall = time.time() - t0
code = 128 + os.WTERMSIG(status) if os.WIFSIGNALED(status) else os.WEXITSTATUS(status)
with open(stats, "a") as f:
    f.write(f"{label}\t{code}\t{wall:.3f}\t{ru.ru_utime:.3f}\t{ru.ru_stime:.3f}\t{ru.ru_maxrss}\n")
if code != 0: print(f"timed.py: {label} exited {code}, see {err}", file=sys.stderr)
sys.exit(code)
