#!/usr/bin/env python3
"""Per window and per target sequence, compare the BED lines of one direct
`impg query` (the binary first in PATH, e.g. the 2026 caller's impg) with the
target intervals of `impg untangle` (plus the window itself, merged with
self-hits that overlap or touch it, as `impg query` does).
usage: compare_counts.py UNTANGLE.bedpe UNTANGLE.cuts.tsv PAF_LIST INDEX MIN_ID MIN_LEN > diff.tsv"""
import subprocess
import sys
import time
from collections import Counter, defaultdict

bedpe, cuts_path, paf_list, index, min_id, min_len = sys.argv[1:7]
print(f"[compare_counts {time.strftime('%F %T %Z')}] start {sys.argv[1:]}", file=sys.stderr)
hits = defaultdict(list)
with open(bedpe) as f:
    next(f)
    for line in f:
        x = line.split('\t')
        hits[(x[0], int(x[1]), int(x[2]))].append((x[3], int(x[4]), int(x[5])))
cuts = defaultdict(list)
with open(cuts_path) as f:
    for line in f:
        if not line.startswith('#'):
            s, p = line.split()
            cuts[s].append(int(p))
n_win = n_same = 0
print("seq\tstart\tend\ttarget\timpg_query_lines\tuntangle_intervals")
for seq in sorted(cuts):
    pts = sorted(cuts[seq])
    for s, e in zip(pts, pts[1:]):
        r = subprocess.run(['impg', 'query', '--alignment-list', paf_list, '-i', index, '-r', f"{seq}:{s}-{e}",
                            '--min-identity', min_id, '--min-output-length', min_len, '--threads', '1', '-v', '0'],
                           capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(f"FATAL: impg query {seq}:{s}-{e} exit {r.returncode}: {r.stderr[:500]}")
        q = Counter(line.split('\t')[0] for line in r.stdout.splitlines() if line)
        u = Counter(t for t, _, _ in hits.get((seq, s, e), []) if t != seq)
        own = sorted([(s, e)] + [(a, b) for t, a, b in hits.get((seq, s, e), []) if t == seq])
        merged, end = 0, None
        for a, b in own:
            if end is None or a > end:
                merged, end = merged + 1, b
            else:
                end = max(end, b)
        u[seq] = merged
        n_win += 1
        n_same += q == u
        for t in sorted(set(q) | set(u)):
            if q[t] != u[t]:
                print(f"{seq}\t{s}\t{e}\t{t}\t{q[t]}\t{u[t]}")
print(f"[compare_counts {time.strftime('%F %T %Z')}] end: {n_same} of {n_win} windows have the same lines per target",
      file=sys.stderr)
