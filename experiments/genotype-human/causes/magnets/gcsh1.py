# GCSH, SYNG: one syncmer of 62 A and one C decides the call. Its reads against the expected ones, its share of the signal, and the calls of all people when it has its expected reads or is left out
import sys, statistics as st
import os
from concurrent.futures import ProcessPoolExecutor
from s2 import *
r = "chr16_81081641_81096825"
with ProcessPoolExecutor(int(os.environ["J"])) as ex:
    for t in ("cmrg-hprc", "cmrg-hgsvc", "cmrg-new"):
        z = cases(t, [r], ex)[r]; R = z.R; sig = lambda x: R.w * x * x; share = [(sig(v["x"]) / sig(v["x"]).sum()) for v in z.P.values()]; k = int(np.argmax(np.median(share, 0))); key = R.keys[k]
        print("==", t, "people", len(z.P), "candidates", R.H, "| the syncmer with most of the signal:", key, "carried by", [R.names[i][0].split("#")[0] + "#" + R.names[i][0].split("#")[1] for i in np.flatnonzero(R.M[:, k])][:6], "of", int((R.M[:, k] > 0).sum()), "weight", round(R.w[k], 2))
        re_ = sum(tuple(sorted(R.call(v["x"], z.W0)[0])) == tuple(sorted(v["cl"])) for v in z.P.values()); d = {q: z.depth(v)[1] for q, v in z.P.items()}
        print("   rebuilt calls equal to the calls of impg", re_, "| reads on it: median", st.median(v["x"][k] for v in z.P.values()), "range", min(v["x"][k] for v in z.P.values()), max(v["x"][k] for v in z.P.values()), "| reads per copy of the region: median", st.median(d.values()), "| share of the signal: median", round(float(np.median([s[k] for s in share])), 3), "range", round(min(s[k] for s in share), 3), round(max(s[k] for s in share), 3), "| true pairs that carry it", sum(z.depth(v)[0][k] > 0 for v in z.P.values()), "| called pairs that carry it", sum((R.M[v["cl"][0]] + R.M[v["cl"][1]])[k] > 0 for v in z.P.values()))
        nb = [q for q, v in z.P.items() if v["bad"]]; w = R.w.copy(); w[k] = 0; W1 = R.setw(w); w2 = R.w.copy()
        for name, f in (("reads as they are", lambda v: (v["x"], z.W0)), ("the syncmer has its expected reads", lambda v: (np.where(np.arange(len(R.keys)) == k, z.expected(v)[0], v["x"]), z.W0)), ("the syncmer is left out of the score", lambda v: (v["x"], W1)), ("control: the 2nd strongest syncmer left out", None)):
            if f is None:
                m = np.median(share, 0).copy(); m[k] = 0; k2 = int(np.argmax(m)); w2[k2] = 0; W2 = R.setw(w2); f = lambda v: (v["x"], W2)
            res = {q: z.right(f(v)[0], v, f(v)[1])[0] for q, v in z.P.items()}
            print("  ", name, "| wrong people", sum(not x for x in res.values()), "of", len(res), "| wrong before that become right", sum(bool(res[q]) for q in nb), "of", len(nb), "| right before that become wrong", sum(not res[q] for q in res if q not in nb), "of", len(res) - len(nb))
