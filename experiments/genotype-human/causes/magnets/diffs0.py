# alignment of two sequences: position map and tandem repeat period
import re, collections
from goodmat import edlib
def path(a, b): return [(int(n), o) for n, o in re.findall(r"(\d+)([=XID])", edlib.align(a, b, mode="NW", task="path")["cigar"])]   # I: bases only in a, D: bases only in b
def lift(a, b):   # position of a -> position of b
    m = []; j = 0
    for n, o in path(a, b):
        if o in "=X": m += range(j, j + n); j += n
        elif o == "I": m += [j] * n
        else: j += n
    return m + [j]
def period(s):   # most frequent distance between two occurrences of the same 12 bases, share of the bases that sit in it
    last = {}; d = collections.Counter()
    for i in range(len(s) - 11):
        k = s[i:i + 12]
        if k in last: d[i - last[k]] += 1
        last[k] = i
    return (d.most_common(1)[0][0], round(d.most_common(1)[0][1] / max(1, len(s) - 11), 2)) if d else (0, 0)
