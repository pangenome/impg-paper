"""Independent events behind the insertion bins. Overlapping regions (a gene, MAL1.core and a tile) count the same
insertion in one haplotype several times. Per bin (ins5-20k, ins>20k) and half: pairs, events (connected components of
cer42 truth-spanning pairs of one haplotype whose truth homolog spans overlap on one contig) and S288C sites (components of
events whose regions overlap on S288C#0); called by PAF -d 10k / 25k / 40k when any pair of the event is called.
Usage: python3 -I r07-events.py W SPECIES_TSV OUT_TSV
"""
import sys, time
from collections import defaultdict
W, species, out = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
cer = {l.split("\t")[0] for l in open(species) if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
reg = {f[0]: (f[3], f[4], int(f[5]), int(f[6])) for f in (l.rstrip("\n").split("\t") for l in list(open(f"{W}/regions/regions.tsv"))[1:])}
D = ("10k", "25k", "40k")
sup = {d: {(l.split("\t")[3].rstrip("\n"), "#".join(l.split("\t")[0].split("#")[:2])) for l in open(f"{W}/runs/paf.d{d}/r0.sup")} for d in D}
binof = lambda x: "ins5-20k" if 5001 <= x < 20001 else "ins>20k" if x >= 20001 else None
P = []
for l in list(open(f"{W}/regions/truth.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    if f[1] in cer and f[2] == "1" and binof(int(f[6])):
        P.append((f[0], f[1], f[3], int(f[4]), int(f[5]), binof(int(f[6]))))


def components(items, linked):
    par = list(range(len(items)))
    find = lambda i: i if par[i] == i else find(par[i])
    for i in range(len(items)):
        for j in range(i):
            if linked(items[i], items[j]):
                par[find(i)] = find(j)
    g = defaultdict(list)
    for i, x in enumerate(items):
        g[find(i)].append(x)
    return list(g.values())


with open(out, "w") as fh:
    fh.write("bin\thalf\tunit\tn\t" + "\t".join(f"called_d{d}" for d in D) + "\n")
    for b in ("ins5-20k", "ins>20k"):
        for hf in ("tuning", "holdout"):
            ps = [p for p in P if p[5] == b and reg[p[0]][0] == hf]
            ev = components(ps, lambda x, y: x[1] == y[1] and x[2] == y[2] and x[3] < y[4] and y[3] < x[4])
            site = components(ev, lambda x, y: any(reg[p[0]][1] == reg[q[0]][1] and reg[p[0]][2] < reg[q[0]][3] and reg[q[0]][2] < reg[p[0]][3] for p in x for q in y))
            called = lambda grp, d: sum(any((p[0], p[1]) in sup[d] for p in g_) for g_ in grp)
            flat = lambda s: [p for e in s for p in e]
            for unit, grp in (("pairs", [[p] for p in ps]), ("events", ev), ("S288C_sites", [flat(s) for s in site])):
                fh.write(f"{b}\t{hf}\t{unit}\t{len(grp)}\t" + "\t".join(str(called(grp, d)) for d in D) + "\n")
            log(f"{b} {hf}: {len(ps)} pairs, {len(ev)} events, {len(site)} S288C sites")
log("end events")
