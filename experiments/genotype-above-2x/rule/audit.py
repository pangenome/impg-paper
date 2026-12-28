"""rule.py on one region with a list of every file that it opens. Usage: audit.py rule.py TEST 1 OUT INPUT... with REGIONS=file"""
import os, runpy, sys
seen = set(); sys.addaudithook(lambda e, a: seen.add(str(a[0])) if e == 'open' and '/moosefs' in str(a[0]) and '/env/' not in str(a[0]) else [seen.add(str(x)) for x in a[1] if '/moosefs' in str(x)] if e == 'subprocess.Popen' else None)
sys.argv = sys.argv[1:]; import concurrent.futures as c
class Here:   # same process, so the hook sees all
    def __init__(s, n): pass
    def __enter__(s): return s
    def __exit__(s, *a): pass
    map = staticmethod(map)
c.ProcessPoolExecutor = Here; runpy.run_path(sys.argv[0], run_name='__main__'); print(*sorted(seen), sep='\n')
