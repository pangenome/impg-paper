# GNU time stand-in (octopus06 has no /usr/bin/time): gtime.py OUT CMD... writes "wall user sys maxrss_KiB" (tab-separated) to OUT, exits with CMD's code.
import os, sys, time, subprocess
t = time.time(); p = subprocess.Popen(sys.argv[2:]); _, st, ru = os.wait4(p.pid, 0); w = time.time() - t
open(sys.argv[1], "w").write(f"{w:.2f}\t{ru.ru_utime:.2f}\t{ru.ru_stime:.2f}\t{ru.ru_maxrss}\n")
sys.exit(os.WEXITSTATUS(st) if os.WIFEXITED(st) else 128 + os.WTERMSIG(st))
