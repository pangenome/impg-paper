#!/usr/bin/env python3
"""Summaries of the octopus09 runs: index before/after, query medians per size, and E1-style row equality.
Usage: 07-summary.py O (run directory). Writes O/tables/query_summary.tsv and O/tables/equality.tsv."""
import collections, os, statistics, sys

O = sys.argv[1]
T = f"{O}/tables"

def rows(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in f]

print("index:")
for r in rows(f"{T}/index.tsv"):
    print("  " + "  ".join(f"{k}={v}" for k, v in r.items()))

with open(f"{T}/query_summary.tsv", "w") as out:
    out.write("setting\tsize\tdone\texit_nonzero\tmedian_wall_s\tmedian_rss_kb\ttotal_rows\n")
    for s in ["before.approx", "after.approx", "after.exact"]:
        p = f"{T}/query.{s}.tsv"
        if not os.path.exists(p):
            print(f"{s}: no table"); continue
        by = collections.defaultdict(list)
        for r in rows(p):
            by[r["size"]].append(r)
        for size in sorted(by, key=int):
            rs = by[size]
            line = [s, size, len(rs), sum(r["exit"] != "0" for r in rs), statistics.median(float(r["wall_s"]) for r in rs),
                    statistics.median(int(r["max_rss_kb"]) for r in rs), sum(int(r["rows"]) for r in rs)]
            out.write("\t".join(map(str, line)) + "\n"); print("\t".join(map(str, line)))

def bed(path):
    with open(path) as f:
        return collections.Counter(l for l in f if l.strip())

def done(path, id_col="id", exit_col="exit"):
    """Region ids whose query finished with exit 0 (a stopped query leaves a partial .bed and no row)."""
    return {r[id_col] for r in rows(path) if r[exit_col] == "0"} if os.path.exists(path) else set()

# Exact before: E1 queries of impg 9d150ec on octopus10 (hprc-index/scripts/12-e1-exact.sh), exit codes copied beside them
e1 = {l.split("\t")[0] for l in open(f"{O}/e1-exact-before.exit.tsv") if l.split("\t")[2] == "0"}
pairs = [("approx", f"{O}/out/before.approx", f"{O}/out/after.approx", done(f"{T}/query.before.approx.tsv") & done(f"{T}/query.after.approx.tsv")),
         ("exact", f"{O}/e1-exact-before", f"{O}/out/after.exact", e1 & done(f"{T}/query.after.exact.tsv"))]
with open(f"{T}/equality.tsv", "w") as out:
    out.write("mode\tsize\tregions\tidentical_regions\trows_before\trows_after\tidentical_rows\n")
    for mode, a, b, ids in pairs:
        acc = collections.defaultdict(lambda: [0, 0, 0, 0, 0])
        for f in sorted(f"{i}.bed" for i in ids):
            x, y = bed(f"{a}/{f}"), bed(f"{b}/{f}")
            k = acc[f.split("_")[0]]
            k[0] += 1; k[1] += x == y; k[2] += sum(x.values()); k[3] += sum(y.values()); k[4] += sum((x & y).values())
        for size in sorted(acc, key=int):
            line = [mode, size] + acc[size]
            out.write("\t".join(map(str, line)) + "\n"); print("\t".join(map(str, line)))
