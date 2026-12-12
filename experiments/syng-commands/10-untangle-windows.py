#!/usr/bin/env python3
"""Per 100 bp window of the strict marker runs that one untangle input misses, the inputs of the call rule (mode clade, metric
identity, sc-ref k5) for two untangle outputs, computed with the functions of introgression 17-opt-grid.py: rank-1 target outside
the query's clade and its identity, S. cerevisiae targets present, 5th-best S. cerevisiae identity (0 when fewer than 5), donor class.
Usage: 10-untangle-windows.py GRID_PY SPECIES CLADES MISSED_TSV NAME_A DIR_A NAME_B DIR_B"""
import sys, time
import numpy as np
grid_py, species_tsv, clades_tsv, missed, na, da, nb, db = sys.argv[1:]
src = open(grid_py).read()
if not src.endswith("\nmain()\n"): sys.exit("%s does not end with its main() call" % grid_py)
g = type(sys)("grid"); exec(compile(src[:-len("main()\n")], grid_py, "exec"), g.__dict__)  # its functions, without running main()
species = {h: g.code(s) for h, s in (l.rstrip("\n").split("\t") for l in open(species_tsv))}
haps = sorted(species); sc_haps = {h for h in haps if species[h] == "Sc"}
clade = dict(l.rstrip("\n").split("\t") for l in open(clades_tsv))
runs = [l.rstrip("\n").split("\t") for l in open(missed)][1:]
print("input\trun\twindow\trank1\trank1_species\trank1_identity\tsc_targets\tsc_k5_identity\tdonor_window")
for name, d in ((na, da), (nb, db)):
    for q in sorted({r[0] + "#0" for r in runs}):
        st_ = clade[q.split("#")[0]]
        excl = {h for h in haps if h != q and (h.split("#")[0] == q.split("#")[0] or clade.get(h.split("#")[0]) == st_)}
        win = g.load_query("%s/%s.bedpe" % (d, q.replace("#", "-")), q, haps, species, excl)
        x = g.window_inputs(win, q, haps, species, excl, sc_haps)["clade", "identity", "k5"]
        allow = np.array([h != q and h not in excl for h in haps]); sp = np.array([species[h] for h in haps])
        nsc = ((win["J"] >= 0) & allow[None, :] & (sp == "Sc")[None, :]).sum(1)
        r1 = np.where(allow[None, :] & (win["J"] >= 0), win["K"], np.iinfo(np.int64).min).argmax(1)
        for r in (r for r in runs if r[0] + "#0" == q):
            c, s, e = r[1], int(r[2]), int(r[3]); ci = win["contigs"].index(c)
            for w in np.flatnonzero((win["cid"] == ci) & (win["en"] > s) & (win["st"] < e)):
                don = x["keep"][w] and x["r1sp"][w] != "Sc" and x["r1val"][w] - x["ref"][w] >= 0.2 and x["r1idn"][w] >= 0.9
                print("%s\t%s:%d-%d\t%d\t%s\t%s\t%.4f\t%d\t%.4f\t%s" % (name, c, s, e, win["st"][w], haps[r1[w]] if x["keep"][w] else "none",
                      x["r1sp"][w] if x["keep"][w] else "-", x["r1val"][w] if x["keep"][w] else 0, nsc[w], x["ref"][w], "yes" if don else "no"))
print("[%s] end" % time.strftime("%FT%T%z"), file=sys.stderr)
