#!/usr/bin/env python3
"""Stand-in for /usr/bin/time -f '%e %M' -o OUT: timerss.py OUT CMD... writes wall seconds and peak child RSS (KiB), exits with CMD's code."""
import resource, subprocess, sys, time
t = time.time(); rc = subprocess.call(sys.argv[2:])
open(sys.argv[1], 'w').write(f'{time.time() - t:.2f} {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}\n')
sys.exit(rc)
