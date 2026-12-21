#!/usr/bin/env python3
"""monitor.py, with PermissionError on /proc/PID/... raised as ProcessLookupError, which monitor.py counts in its 'vanished'
column: a PID of the run's tree that exits and is reused by another user's process between two reads. On lambda01 the
per-pair run (thousands of short FastGA processes) stopped monitor.py with "Permission denied: '/proc/585823/fd'".
Same arguments as monitor.py; each case is logged."""
import functools, os, runpy, sys, time
def proc_safe(f):
    @functools.wraps(f)
    def g(p, *a, **k):
        try: return f(p, *a, **k)
        except PermissionError as e:
            if not str(p).startswith('/proc/'): raise
            print(f"[{time.strftime('%F %T %Z')}] monitor_perm: {e}, counted as vanished", file=sys.stderr, flush=True)
            raise ProcessLookupError(str(e)) from e
    return g
os.listdir, os.readlink, os.stat = proc_safe(os.listdir), proc_safe(os.readlink), proc_safe(os.stat)
sys.argv[0] = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'monitor.py')
runpy.run_path(sys.argv[0], run_name='__main__')
