#!/usr/bin/env python3
"""Wall time and peak memory of every impg command of 02-impg.sh. Usage: 18-runs.py WORKDIR; writes WORKDIR/tables/runs.summary.tsv"""
import sys, numpy as np
W = sys.argv[1]; R = [l.rstrip("\n").split("\t") for l in open(f"{W}/runs.tsv")][1:]
print(f"{len(R)} processes, {sum(r[2] != '0' for r in R)} failed, {sum(float(r[4]) + float(r[5]) for r in R) / 3600:.1f} CPU hours", file=sys.stderr)
with open(f"{W}/tables/runs.summary.tsv", "w") as f:
    print("regions", "command", "processes", "wall_s_median", "wall_s_max", "max_rss_GB_median", "max_rss_GB_max", sep="\t", file=f)
    for g in ("genes", "windows"):
        for c in ("hap", "ind", "pca10", "pca", "dist", "maf", "gfa", "fasta"):
            v = np.array([(float(r[3]), int(r[6]) * 1024 / 1e9) for r in R if r[1] == c and (r[0][0] == "w") == (g == "windows")])
            if len(v): print(g, c, len(v), *(f"{x:.2f}" for x in (np.median(v[:, 0]), v[:, 0].max(), np.median(v[:, 1]), v[:, 1].max())), sep="\t", file=f)
