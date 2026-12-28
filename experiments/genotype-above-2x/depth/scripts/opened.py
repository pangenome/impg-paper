#!/usr/bin/env python3
"""Runs a script of this folder and prints every folder outside of the Python installation where it opens a file, with the number of files (proof that a rule never opens the truth or the quality values). Usage: opened.py OUT SCRIPT ARGUMENTS..."""
import collections, os, runpy, sys
out = sys.argv[1]; sys.argv = sys.argv[2:]; sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0]))); fd = os.open(out + '.log', os.O_WRONLY | os.O_CREAT | os.O_TRUNC | os.O_APPEND)
def hook(e, a):
    if e == 'open' and isinstance(a[0], (str, bytes)): os.write(fd, (os.path.abspath(os.fsdecode(a[0])) + '\n').encode())
    if e == 'subprocess.Popen': os.write(fd, (' '.join(map(str, a[1])) + '\n').encode())   # zcat of the read files
sys.addaudithook(hook)
try: runpy.run_path(sys.argv[0], run_name='__main__')
finally:
    c = collections.Counter(os.path.dirname(l.strip()) for l in open(out + '.log') if '/python' not in l and '/lib/' not in l and '__pycache__' not in l)
    with open(out, 'w') as o: [print(k, n, sep='\t', file=o) for k, n in sorted(c.items())]
