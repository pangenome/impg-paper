# the COSIGT calls of cosrun.sh against the calls of the benchmark
import glob, collections
from load import *
rows, best = load(); c = collections.Counter(); base = lambda n: n.split("(")[0]
for f in glob.glob("cos/*/*/*.call.tsv"):
    _, t, r, s = f.split("/"); s = s.split(".")[0]; x = open(f).read().split("\n")[1].split("\t"); y = rows[t]["COSIGT"].get((s, r))
    if y is None or y[7] != "ok": c[t, "no benchmark call"] += 1; continue
    c[t, "same pair" if sorted(x[1:3]) == sorted(map(base, y[1:3])) else "other pair"] += 1
print(dict(c))
