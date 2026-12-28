# people and regions where COSIGT must run again to know its reads per node, "TEST REGION PERSON" on stdout, longest region first
# coslist.py four: the four regions, all people of the three CMRG tests | coslist.py HAP.tsv (maggraph.py with NOREADS=1): every other region with a magnet that is not a tie, the wrong people on it and 5 right people (drawn with seed 1, sv-hgsvc apart because its graphs came later)
import sys, collections, random, pickle
from load import *
R4 = ("chr9_128702503_128720916", "chr11_627187_643988", "chr16_46689018_46699019", "chr16_81081641_81096825"); rows, best = load(); ok = collections.defaultdict(set); o = []; n = collections.Counter()
for t in SIX:
    for (s, r), y in rows[t]["COSIGT"].items():
        if y[7] == "ok": ok[t, r].add(s)
if sys.argv[1] == "four": o = [(t, r, s) for t in SIX[:3] for r in R4 for s in ok[t, r]]
else:
    W = pickle.load(open("wrong.pkl", "rb")); need = collections.defaultdict(set)
    for l in open(sys.argv[1]):
        x = l.rstrip("\n").split("\t")
        if x[5] == "no reads per node" and x[2] not in R4: need[x[0], x[2]].add(x[4])
    for T in ([t for t in SIX if t != "sv-hgsvc"], ["sv-hgsvc"]):
        g = random.Random(1)
        for t, r in sorted(k for k in need if k[0] in T): right = sorted(ok[t, r] - {s for s, _, _ in W[t, "COSIGT", r]}); c = g.sample(right, min(5, len(right))); o += [(t, r, s) for s in (*need[t, r], *c)]; n[t, "wrong people"] += len(need[t, r]); n[t, "right people"] += len(c)
o.sort(key=lambda x: (int(x[1].split("_")[1]) - int(x[1].split("_")[2]), x)); print(*(" ".join(x) for x in o), sep="\n"); print(len(o), "jobs", dict(n), file=sys.stderr)
