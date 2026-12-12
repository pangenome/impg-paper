#!/usr/bin/env python3
"""Runs found by one caller and missed by the other, from the missed-run files of 33-runscore.py, with run length, markers, distance to the
contig end and the identity class of 40-run-identity.py (if the run is there).
Usage: 46-run-diff.py RUNS MISSED_A MISSED_B IDENTITY_TSV > TSV"""
import csv, sys, time
R, MA, MB, ID = sys.argv[1:5]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
key = lambda r: (r["hap_contig"], r["hap_start"], r["hap_end"])
runs = {key(r): r for r in rd(R)}
ma, mb = {key(r) for r in rd(MA)}, {key(r) for r in rd(MB)}
assert ma <= runs.keys() and mb <= runs.keys(), "missed runs not in the run file"
idn = {(r["hap_contig"], r["hap_start"], r["hap_end"]): r["closer"] for r in rd(ID)} if ID != "-" else {}
print("side\thaplotype\thap_contig\thap_start\thap_end\tlength\tsp_markers\tdbvpg_contig\tcloser")
for side, ks in (("found_by_A_only", mb - ma), ("found_by_B_only", ma - mb)):
    for k in sorted(ks):
        r = runs[k]
        print("\t".join([side, r["haplotype"], k[0], k[1], k[2], str(int(k[2]) - int(k[1])), r["sp_markers"], r["dbvpg_contig"], idn.get(k, "not_in_identity")]))
print("[%s] %s: A misses %d, B misses %d, found by A only %d, by B only %d" % (time.strftime("%F %T %Z"), R, len(ma), len(mb), len(mb - ma), len(ma - mb)), file=sys.stderr)
