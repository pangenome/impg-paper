#!/usr/bin/env python3
"""timecpu.py OUT CMD...: writes wall seconds, peak child RSS (KiB) and child user+sys CPU seconds to OUT, exits with CMD's code."""
import resource, subprocess, sys, time
t = time.time(); rc = subprocess.call(sys.argv[2:]); wall = time.time() - t
r = resource.getrusage(resource.RUSAGE_CHILDREN)
open(sys.argv[1], 'w').write(f'{wall:.2f} {r.ru_maxrss} {r.ru_utime + r.ru_stime:.1f}\n')
sys.exit(rc)
