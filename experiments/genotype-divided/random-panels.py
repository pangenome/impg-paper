# Run in lambda01 ci-tmp/genofix-final/simcontigs. Position of every called contig in the random panels: dbd0b24 against 326341c. A contig is right when it overlaps an interval of its allele by half of their union, as in rand.py
import json, re
from collections import Counter
T = Counter(); lost = []
for s in (5000, 6000, 7000):
    A = [json.loads(l) for l in open(f"../out/randk.m4f.{s}.jsonl")]; B = [json.loads(l) for l in open(f"out/randk.{s}.jsonl")]; print(s, "panels", len(A), len(B)); c = Counter()
    for a, b in zip(A, B):
        iv = {}
        for h, L in a["info"].get("alleles", {}).items():
            for n, x, y in L: iv.setdefault(n, []).append((h, x, y))
        def pieces(call):
            out = []
            for hap in call.split(","):
                P = [re.fullmatch(r"(.+):(\d+)-(\d+)\([+-]\)", p) for p in hap.split(";")]
                if not all(P): return None
                out.append([max([max(0, min(int(m[3]), y) - max(int(m[2]), x)) / (max(int(m[3]), y) - min(int(m[2]), x)) for _, x, y in iv.get(m[1], [])] or [0]) >= .5 for m in P])
            return out
        for x, y in zip(a["calls"], b["calls"]):
            f, g = x["res"]["fix"], y["res"]["fix"]; F, G = pieces(f["call"]), pieces(g["call"]); c["calls"] += 1
            if F is not None: assert all(map(all, F)) == f["at"], (F, f)
            for t, P, r in (("old", F, f), ("new", G, g), ("main", pieces(x["res"]["base"]["call"]), x["res"]["base"])):
                c[t + " right"] += r["ok"]; c[t + " no call"] += P is None
                if P is None: continue
                c[t + " right, every contig at the allele"] += r["ok"] and all(map(all, P)); c[t + " right, one contig of each at the allele"] += r["ok"] and all(map(any, P)); c[t + " contigs"] += sum(map(len, P)); c[t + " contigs at the allele"] += sum(map(sum, P))
            if f["ok"] != g["ok"]: c["right->wrong" if f["ok"] else "wrong->right"] += 1; lost.append((f["ok"], a["info"]["seed"], x["truth"], {h: a["info"]["ev"][h] for h in x["truth"]}, a["info"]["region"], {h: a["info"]["alleles"][h] for h in x["truth"]}, f["sim"], f["call"], g["sim"], g["call"]))
    for k in sorted(c): print("   ", k, c[k])
    T += c
print("ALL"); [print("   ", k, T[k]) for k in sorted(T)]
for l in sorted(lost, key=str): print("->wrong" if l[0] else "->right", *[str(q)[:330] for q in l[1:]])
