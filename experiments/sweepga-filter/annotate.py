#!/usr/bin/env python3
"""Turn minimap2 hits of R64 repeat features on yeast11 into repeat intervals per yeast11 sequence.
Usage: annotate.py PAF MIN_QCOV MIN_ID OUT_BED
A hit counts when it covers >= MIN_QCOV of the feature and has identity (matches / block length) >= MIN_ID.
Output BED: seq, start, end, class, feature name, identity, query coverage."""
import sys, time, collections
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
paf, qcov, mid, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
log(f"inputs paf={paf} min_qcov={qcov} min_id={mid} out={out}")
kept, drop = collections.Counter(), collections.Counter()
with open(out, "w") as o:
    for l in open(paf):
        c = l.split("\t")
        cls = c[0].split("|")[0]
        cov = (int(c[3]) - int(c[2])) / int(c[1]); ident = int(c[9]) / int(c[10])
        if cov < qcov: drop[cls, "qcov"] += 1; continue
        if ident < mid: drop[cls, "identity"] += 1; continue
        kept[cls] += 1
        o.write(f"{c[5]}\t{c[7]}\t{c[8]}\t{cls}\t{c[0]}\t{ident:.4f}\t{cov:.3f}\n")
log(f"kept hits per class {dict(kept)}; dropped (class, reason) {dict(drop)}")
