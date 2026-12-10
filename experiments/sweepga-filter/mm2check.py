#!/usr/bin/env python3
"""Check syng-only rows with minimap2: align the query tile to the row sequence, one pair at a time.
Usage: mm2check.py OVERLAP_ROWS_TSV FASTA MINIMAP2 OUT_TSV
For each row with status syng_only: minimap2 -c -x asm20 --secondary=no (target = row sequence, query = 100 kb tile).
Reports the number of primary alignments, the longest one (row-side length, identity = matches / block length) and the
row bp covered by all primary alignments."""
import sys, csv, subprocess, tempfile, os, time
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
rows_f, fa, mm2, out = sys.argv[1:5]
log(f"inputs rows={rows_f} fasta={fa} minimap2={mm2} out={out}")
rows = [x for x in csv.DictReader(open(rows_f), delimiter="\t") if x["status"] == "syng_only"]
need = {x["target"] for x in rows} | {x["query"].split(":")[0] for x in rows}
seq, name = {}, None
for l in open(fa):
    if l.startswith(">"): name = l[1:].split()[0]; seq[name] = [] if name in need else None
    elif seq.get(name) is not None: seq[name].append(l.strip())
seq = {k: "".join(v) for k, v in seq.items() if v is not None}
log(f"syng-only rows {len(rows)}, sequences loaded {len(seq)}")
with open(out, "w") as o, tempfile.TemporaryDirectory() as td:
    o.write("tile\tquery\ttarget\tstart\tend\tlen\tn_primary\tbest_row_aln_bp\tbest_identity\trow_bp_covered\n")
    for x in rows:
        q, r = x["query"].split(":"); qs, qe = map(int, r.split("-")); s, e = int(x["start"]), int(x["end"])
        open(f"{td}/q.fa", "w").write(f">q\n{seq[q][qs:qe]}\n"); open(f"{td}/t.fa", "w").write(f">t\n{seq[x['target']][s:e]}\n")
        p = subprocess.run([mm2, "-c", "-x", "asm20", "--secondary=no", "-t", "1", f"{td}/t.fa", f"{td}/q.fa"], capture_output=True, text=True, check=True)
        hits = [l.split("\t") for l in p.stdout.splitlines()]
        best = max(hits, key=lambda c: int(c[8]) - int(c[7]), default=None)
        iv = sorted((int(c[7]), int(c[8])) for c in hits); cov, ce = 0, -1
        for a, b in iv:
            if b > ce: cov += b - max(a, ce); ce = b
        o.write("\t".join(map(str, [x["tile"], x["query"], x["target"], s, e, e - s, len(hits),
                 int(best[8]) - int(best[7]) if best else 0, f"{int(best[9])/int(best[10]):.4f}" if best else "NA", cov])) + "\n")
log("done")
