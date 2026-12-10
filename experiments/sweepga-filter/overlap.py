#!/usr/bin/env python3
"""How much of syng's other-chromosome Ty/LTR rows the aligner rows cover, per tile and target sequence.
Usage: overlap.py SYNG_CLASS_TSV OUT_PREFIX NAME=CLASS_TSV...
For each syng other-chromosome row with content class Ty/LTR: bp covered by the union of each method's rows of the same tile on the
same target sequence (any kind). Writes OUT_PREFIX.rows.tsv (one line per syng Ty/LTR row, covered bp per method) and prints totals.
A row is 'syng-only' when no method covers any of its bp."""
import sys, csv, collections, time
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
syng_f, outp, meths = sys.argv[1], sys.argv[2], [a.split("=", 1) for a in sys.argv[3:]]
log(f"inputs syng={syng_f} out={outp} methods={[m for m, _ in meths]}")
def load(f):
    d = collections.defaultdict(list)
    for x in csv.DictReader(open(f), delimiter="\t"): d[x["tile"], x["target"]].append((int(x["start"]), int(x["end"])))
    for k, v in d.items():
        v.sort(); m = []
        for s, e in v:
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        d[k] = m
    return d
M = [(n, load(f)) for n, f in meths]
cov = lambda iv, s, e: sum(max(0, min(e, b) - max(s, a)) for a, b in iv)
tot = collections.Counter(); rows = []
for x in csv.DictReader(open(syng_f), delimiter="\t"):
    if x["kind"] != "other" or x["content_class"] != "Ty/LTR": continue
    s, e = int(x["start"]), int(x["end"]); L = e - s
    c = [cov(d.get((x["tile"], x["target"]), []), s, e) for _, d in M]
    tot["rows"] += 1; tot["bp"] += L
    for (n, _), v in zip(M, c): tot[n] += v; tot[n, "rows_any"] += v > 0
    any_cov = max(c) > 0; tot["syng_only_rows"] += not any_cov; tot["syng_only_bp"] += 0 if any_cov else L
    rows.append([x["tile"], x["query"], x["target"], s, e, L, x["hap"], x["ty_bp"]] + c + ["syng_only" if not any_cov else "covered"])
with open(outp + ".rows.tsv", "w") as o:
    o.write("\t".join(["tile", "query", "target", "start", "end", "len", "hap", "ty_bp"] + [n for n, _ in M] + ["status"]) + "\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
print(f"syng other-chromosome Ty/LTR rows {tot['rows']}, {tot['bp']/1e6:.2f} Mb")
for n, _ in M: print(f"{n}\tcovered {tot[n]/1e6:.2f} Mb ({100*tot[n]/max(1,tot['bp']):.1f}% of bp)\trows with any overlap {tot[n,'rows_any']} ({100*tot[n,'rows_any']/max(1,tot['rows']):.1f}%)")
print(f"syng-only rows (no method covers any bp) {tot['syng_only_rows']}, {tot['syng_only_bp']/1e6:.2f} Mb")
