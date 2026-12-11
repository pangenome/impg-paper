#!/usr/bin/env python3
"""Agreement of two tile runs (impg on TPA vs impg on PAF): rows identical as BED lines, rows only in one run, and bp of the symmetric difference
of the per-contig unions (all target contigs, self included). Usage: compare.py WINDOWS_TSV RUNS_DIR RUN_A RUN_B OUT_TSV [N_EXAMPLES]"""
import sys, collections
wtsv, rdir, ra, rb, out = sys.argv[1:6]; nex = int(sys.argv[6]) if len(sys.argv) > 6 else 10
tiles = [(i, t[0]) for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
def union(iv):
    res = []
    for a, b in sorted(iv):
        if res and a <= res[-1][1]: res[-1][1] = max(res[-1][1], b)
        else: res.append([a, b])
    return res
def inter(A, B):
    i = j = s = 0
    while i < len(A) and j < len(B):
        s += max(0, min(A[i][1], B[j][1]) - max(A[i][0], B[j][0]))
        if A[i][1] < B[j][1]: i += 1
        else: j += 1
    return s
c = collections.Counter(); ex = []
for ti, reg in tiles:
    la = collections.Counter(open(f"{rdir}/{ra}/{ti}.bed").read().splitlines()); lb = collections.Counter(open(f"{rdir}/{rb}/{ti}.bed").read().splitlines())
    c["rows_a"] += sum(la.values()); c["rows_b"] += sum(lb.values()); c["rows_same"] += sum((la & lb).values())
    oa, ob = la - lb, lb - la; c["rows_only_a"] += sum(oa.values()); c["rows_only_b"] += sum(ob.values()); c["tiles_differing"] += bool(oa or ob)
    for x in sorted(oa)[:2]:
        if len(ex) < nex: ex.append(f"{reg}\tonly_{ra}\t{x}")
    for x in sorted(ob)[:2]:
        if len(ex) < nex: ex.append(f"{reg}\tonly_{rb}\t{x}")
    U = {}
    for tag, lines in (("a", la), ("b", lb)):
        d = collections.defaultdict(list)
        for l in lines:
            f = l.split("\t"); d[f[0]].append((int(f[1]), int(f[2])))
        U[tag] = {k: union(v) for k, v in d.items()}
    for k in set(U["a"]) | set(U["b"]):
        A, B = U["a"].get(k, []), U["b"].get(k, []); x = inter(A, B)
        c["bp_a"] += sum(e - s for s, e in A); c["bp_b"] += sum(e - s for s, e in B); c["bp_shared"] += x
with open(out, "w") as o:
    o.write(f"run_a\t{ra}\nrun_b\t{rb}\n" + "".join(f"{k}\t{c[k]}\n" for k in ("rows_a", "rows_b", "rows_same", "rows_only_a", "rows_only_b", "tiles_differing", "bp_a", "bp_b", "bp_shared")))
    o.write(f"bp_only_a\t{c['bp_a']-c['bp_shared']}\nbp_only_b\t{c['bp_b']-c['bp_shared']}\n")
    for e in ex: o.write(f"example\t{e}\n")
print(open(out).read())
