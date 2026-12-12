#!/usr/bin/env python3
"""Join each case (region, haplotype, PAF-only interval) with the competition chains of its haplotype. Prints per case: the syntenic
chain (on the PAF interval's contig and overlapping it on the target; the longest by query span), its query span and target span,
whether the query region +-50 kb or the syntenic chain's target +-50 kb reaches past a contig end, and the winning chain(s) that
overlap the syntenic chain on the query axis. Usage: 19-chain-ends.py DIR REGIONS_BED FAI > TSV"""
import sys, os
d, regf, fai = sys.argv[1:4]
J = 50000
ln = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
reg = {l.split()[3]: (l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(regf)}
print("region\thaplotype\tpaf_interval\tsyntenic_chain\tsyn_query_span\tsyn_target_span\tsyn_won\tquery_flank_cut\ttarget_flank_cut\twinner_chain\twinner_query_span\twinner_anchors")
for l in open(os.path.join(d, "cases.tsv")):
    n, h, c, s, e, _ = l.rstrip("\n").split("\t"); s, e = int(s), int(e)
    rows = [x.rstrip("\n").split("\t") for x in open(os.path.join(d, n + ".chains.tsv"))]
    # columns: region query hap genome strand qlo qhi tstart tend anchors won
    ch = [(r[3], r[4], int(r[5]), int(r[6]), int(r[7]), int(r[8]), int(r[9]), r[10] == "true") for r in rows if r[2] == h]
    syn = [x for x in ch if x[0] == c and x[4] < e and s < x[5]]
    q = reg[n]; qcut = q[1] - J < 0 or q[2] + J > ln[q[0]]
    if not syn:
        print("%s\t%s\t%s:%d-%d\tnone\t\t\t\t%s\t\t\t\t" % (n, h, c, s, e, qcut)); continue
    y = max(syn, key=lambda x: x[3] - x[2])
    tcut = y[4] - J < 0 or y[5] + J > ln[y[0]]
    win = [x for x in ch if x[7] and x[2] < y[3] and y[2] < x[3] and x != y]
    w = max(win, key=lambda x: x[3] - x[2]) if win else None
    print("%s\t%s\t%s:%d-%d\t%s:%d-%d(%s)\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s" % (n, h, c, s, e, y[0], y[4], y[5], y[1], y[3] - y[2], y[5] - y[4], y[7], qcut, tcut,
          ("%s:%d-%d(%s)" % (w[0], w[4], w[5], w[1])) if w else "none", (w[3] - w[2]) if w else "", w[6] if w else ""))
