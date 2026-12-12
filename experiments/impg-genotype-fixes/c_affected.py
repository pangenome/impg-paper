"""Per region graph of genotype-genes: the S288C#0 P-line length and how many P-lines are longer, i.e. the paths that
genotype cos --graph --target-path '<S288C path>:0-<length>' (graph_region.sh) cut to the S288C length on main e1aad21.
Usage: python3 c_affected.py GRAPH_DIR... > tsv"""
import sys
print("set\tregion\tref_paths\tref_len\tpaths\tlonger_paths\tmax_len")
for d in sys.argv[1:]:
    seg, paths = {}, {}
    for line in open(f"{d}/g.gfa"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            seg[f[1]] = len(f[2])
        elif f[0] == "P":
            paths[f[1]] = f[2]
    lens = {n: sum(seg[s[:-1]] for s in w.split(",")) for n, w in paths.items()}
    ref = [n for n in lens if n.startswith("S288C#0#")]
    if not ref:
        sys.exit(f"{d}: no S288C#0 path")
    r = lens[ref[0]]  # graph_region.sh takes the first S288C#0 path in file order
    parts = d.rstrip("/").split("/")
    print(f"{parts[-2]}\t{parts[-1]}\t{len(ref)}\t{r}\t{len(lens)}\t{sum(v > r for v in lens.values())}\t{max(lens.values())}")
