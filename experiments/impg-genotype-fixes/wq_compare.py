"""Compare impg graph coverage with gafpack 0.1.3 on one region graph and one sample.
impg value per node: the pack's weighted_bp column if present (impg project --weight-queries), else the visit count.
gafpack: --coverage-column output, one value per segment ID from the smallest to the largest.
Prints: nodes, nodes nonzero in either, nodes differing (|a-b| > 1e-9 * max(1, |b|)), max |a-b|, for the value and
for the value divided by segment length (impg length-normalized sample weight vs gafpack --len-scale).
Usage: python3 wq_compare.py GFA IMPG_PACK GAFPACK_W GAFPACK_LW LABEL"""
import sys
gfa, pack, gw, glw, label = sys.argv[1:]
seg = {int(f[1]): len(f[2]) for f in (l.rstrip("\n").split("\t") for l in open(gfa)) if f[0] == "S"}
lo = min(seg)
def column(path):
    v = [float(x) for x in open(path).read().split("\n") if x and not x.startswith("#")]
    if len(v) != max(seg) - lo + 1:
        sys.exit(f"{path}: {len(v)} values for segment IDs {lo}..{max(seg)}")
    return {lo + i: x for i, x in enumerate(v)}
g, gl = column(gw), column(glw)
imp = {}
for l in open(pack):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    imp[int(f[0])] = float(f[2]) if len(f) > 2 else float(f[1])
def diff(a, b):
    nz = [n for n in seg if a.get(n, 0.0) or b.get(n, 0.0)]
    d = [abs(a.get(n, 0.0) - b.get(n, 0.0)) for n in nz]
    bad = sum(abs(a.get(n, 0.0) - b.get(n, 0.0)) > 1e-9 * max(1.0, abs(b.get(n, 0.0))) for n in nz)
    return len(nz), bad, max(d, default=0.0)
print("\t".join(map(str, (label, len(seg)) + diff(imp, g) + diff({n: x / seg[n] for n, x in imp.items()}, gl))))
