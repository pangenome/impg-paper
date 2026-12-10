#!/usr/bin/env python3
"""Part A summaries from window_filter.tsv, node_counts.tsv, ref_syncmers.tsv and dropped_nodes.annot.tsv.

Usage: 07_partA_summary.py W   (writes W/a/partA_*.tsv and prints them)
Counts are occurrences of the syncmer in the 215 yeast11 sequences, both strands; impg's GBWT count is 2x.
Percentiles are nearest-rank.
"""
import sys, math, collections, statistics

W = sys.argv[1]
A = f"{W}/a"
q = lambda v, p: v[max(1, math.ceil(p * len(v))) - 1]

count, nhap = {}, {}
with open(f"{A}/node_counts.tsv") as f:
    next(f)
    for l in f:
        n, c, _, _, h = l.split("\t")
        count[int(n)], nhap[int(n)] = int(c), int(h)
ref_nodes = set()
with open(f"{A}/ref_syncmers.tsv") as f:
    next(f)
    for l in f:
        ref_nodes.add(abs(int(l.split("\t")[2])))
rows = []
with open(f"{A}/dropped_nodes.annot.tsv") as f:
    h = next(f).rstrip("\n").split("\t")
    for l in f:
        rows.append(dict(zip(h, l.rstrip("\n").split("\t"))))
wf = []
with open(f"{A}/window_filter.tsv") as f:
    h = next(f).rstrip("\n").split("\t")
    for l in f:
        wf.append(dict(zip(h, l.rstrip("\n").split("\t"))))

def dist(vals):
    v = sorted(vals)
    return f"{len(v)}\t{v[0]}\t{q(v, 0.25)}\t{statistics.median(v)}\t{q(v, 0.75)}\t{q(v, 0.99)}\t{v[-1]}"

with open(f"{A}/partA_summary.tsv", "w") as o:
    o.write("kind\tfraction\twindows\twindows_dropping_ge1\tdropped_rows\tdistinct_dropped_nodes\n")
    for kind in ("tile", "whole"):
        for fr in ("0.0005", "0.005", "0.05"):
            ws = [w for w in wf if w["kind"] == kind]
            d = [r for r in rows if r["kind"] == kind and r["fraction"] == fr]
            o.write(f"{kind}\t{fr}\t{len(ws)}\t{sum(1 for w in ws if int(w['drop_' + fr]) > 0)}\t{len(d)}\t{len({r['node'] for r in d})}\n")
with open(f"{A}/partA_count_distribution.tsv", "w") as o:
    o.write("set\tn\tmin\tp25\tmedian\tp75\tp99\tmax\n")
    o.write(f"all_nodes_yeast11\t{dist(count.values())}\n")
    o.write(f"all_distinct_S288C_nodes\t{dist([count[n] for n in ref_nodes])}\n")
    for kind in ("tile", "whole"):
        for fr in ("0.0005", "0.005", "0.05"):
            d = {int(r["node"]) for r in rows if r["kind"] == kind and r["fraction"] == fr}
            o.write(f"dropped_{kind}_{fr}\t{dist([count[n] for n in d])}\n")
    o.write(f"nhap_all_distinct_S288C_nodes\t{dist([nhap[n] for n in ref_nodes])}\n")
    for kind in ("tile", "whole"):
        d = {int(r["node"]) for r in rows if r["kind"] == kind and r["fraction"] == "0.0005"}
        o.write(f"nhap_dropped_{kind}_0.0005\t{dist([nhap[n] for n in d])}\n")
with open(f"{A}/partA_classes.tsv", "w") as o:
    o.write("kind\tfraction\tclass\tdistinct_nodes\tdropped_rows\n")
    for kind in ("tile", "whole"):
        for fr in ("0.0005", "0.005", "0.05"):
            d = [r for r in rows if r["kind"] == kind and r["fraction"] == fr]
            cn = collections.defaultdict(set)
            cr = collections.Counter()
            for r in d:
                cn[r["class"]].add(r["node"])
                cr[r["class"]] += 1
            for c in sorted(cr, key=lambda c: -cr[c]):
                o.write(f"{kind}\t{fr}\t{c}\t{len(cn[c])}\t{cr[c]}\n")
with open(f"{A}/partA_top_nodes_0.0005.tsv", "w") as o:
    o.write("node\tcount\tn_haplotypes\tclass\twindows\tS288C_positions\tcount_over_window_median\tcount_over_window_p99\tr64_lift\tr64_repeat_features\tr64_genes\tcontent_classes\tdist_to_chrom_end\tmin_spacing_in_window\n")
    by = collections.defaultdict(list)
    for r in rows:
        if r["fraction"] == "0.0005":
            by[r["node"]].append(r)
    for n in sorted(by, key=lambda n: (-count[int(n)], int(n))):
        rs = by[n]
        r0 = rs[0]
        pos = sorted({r['window'].split(':')[0].split('#')[-1] + ':' + p for r in rs for p in r['positions_in_window'].split(',')})
        o.write(f"{n}\t{r0['count']}\t{r0['n_haplotypes']}\t{r0['class']}\t{';'.join(r['window'] for r in rs)}\t{','.join(pos)}\t"
                f"{';'.join(r['count_over_median'] for r in rs)}\t{';'.join(r['count_over_p99'] for r in rs)}\t"
                f"{r0['r64_lift']}\t{r0['r64_repeat_features']}\t{r0['r64_genes']}\t{r0['content_classes']}\t{r0['dist_to_chrom_end']}\t{r0['min_spacing_in_window']}\n")
for fn in ("partA_summary", "partA_count_distribution", "partA_classes"):
    print(f"== {fn}")
    print(open(f"{A}/{fn}.tsv").read())
