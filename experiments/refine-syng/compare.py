"""Join impg refine outputs (refine table + support BED) of several runs by region name.

For each region and run: refined start-end, support before and after, left and right extension, and the spanning
haplotypes (PanSN sample#haplotype of the support BED). Writes one TSV and, per region, the haplotypes only in one run.
Usage: python3 -I compare.py OUT_TSV DIR RUN [RUN...]   (reads DIR/RUN.tsv and DIR/RUN.support.bed)
"""
import sys, time

out, d, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
log = lambda m: print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
log(f"start: runs {runs} in {d}")
tab, haps, order = {}, {}, []
for r in runs:
    for line in open(f"{d}/{r}.tsv"):
        if line.startswith("#"):
            continue
        c, s, e, name, before, after, left, right = line.rstrip("\n").split("\t")
        tab[r, name] = (int(s), int(e), int(before), int(after), int(left), int(right))
        if name not in order:
            order.append(name)
    for line in open(f"{d}/{r}.support.bed"):
        seq, s, e, name = line.rstrip("\n").split("\t")
        haps.setdefault((r, name), set()).add("#".join(seq.split("#")[:2]))
    log(f"{r}: {sum(1 for k in tab if k[0] == r)} regions, {sum(len(v) for k, v in haps.items() if k[0] == r)} region-haplotype supports")
with open(out, "w") as fh:
    fh.write("region\t" + "\t".join(f"{r}.{c}" for r in runs for c in ("start", "end", "before", "after", "left", "right")) + "\tonly_" + runs[0] + "\tonly_" + runs[1] + "\n")
    for name in order:
        row = [name]
        for r in runs:
            row += [str(x) for x in tab[r, name]]
        a, b = haps.get((runs[0], name), set()), haps.get((runs[1], name), set())
        row += [",".join(sorted(a - b)) or "-", ",".join(sorted(b - a)) or "-"]
        fh.write("\t".join(row) + "\n")
same = sum(tab[runs[0], n][3] == tab[runs[1], n][3] for n in order)
log(f"end: {len(order)} regions, {same} with the same support after refine in {runs[0]} and {runs[1]}; table {out}")
