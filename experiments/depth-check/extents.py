#!/usr/bin/env python3
"""The four classes with each base once, for every set of alignments. Extents: from the start to the end of a record, as impg counts. Aligned columns: without the bases that face a gap.
samples: all 47 (also by place), the 45 without the two farthest outgroup samples (S. eubayanus CL216 and S. kudriavzevii CR85), and the 42 of S. cerevisiae, each on the sequences of these samples only.
Classes: all samples, more than half, more than a tenth, the rest. pairs: base and other sample.
Usage: extents.py FASTA.fai MASK_DIR PLACES.bed GROUPS.tsv SETTING... > extents.tsv"""
import sys
import numpy as np
fai, M, places, groups, settings = *sys.argv[1:5], sys.argv[5:]
seqs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(fai)]; samples = sorted({n.split("#")[0] for n, _ in seqs}); total = sum(k for _, k in seqs)
species = {l.split("#")[0]: l.rstrip("\n").split()[-1] for l in open(groups)}; bit = {s: 1 << i for i, s in enumerate(samples)}
own = np.concatenate([np.full(k, bit[n.split("#")[0]], np.uint64) for n, k in seqs]); loc = np.zeros(total, np.uint8); off, P, o = {}, ["other"], 0
for n, k in seqs: off[n] = o; o += k
for l in open(places):
    n, a, b, x = l.rstrip("\n").split("\t")
    if x not in P: P.append(x)
    loc[off[n] + int(a):off[n] + int(b)] = P.index(x)
subset = {"47": set(samples), "45 without CL216 and CR85": {s for s in samples if species[s] not in ("eubayanus", "kudriavzevii")}, "42 S. cerevisiae": {s for s in samples if species[s] in ("cerevisiae", "AIS")}}
assert [len(x) for x in subset.values()] == [47, 45, 42]
print("samples", "alignments", "counted_by", "place", "bp", "all_samples", "more_than_half", "more_than_a_tenth", "the_rest", "pairs", sep="\t")
sets = [("FastGA of the paper", "col", "ext"), ("FastGA before the filter", "raw", "raw.ext"), ("FastGA, only the 1:1 step", "only1to1", "only1to1.ext"), ("FastGA, only the scaffold step", "onlyscaffold", "onlyscaffold.ext"), *((f"minimap2 {s}", s, f"{s}.ext") for s in settings)]
for name, col, ext in sets:
    for how, f in (("extents", ext), ("aligned columns", col)):
        n = {s: np.zeros((len(P), 48), np.int64) for s in subset}; m = np.memmap(f"{M}/{f}.mask", np.uint64, "r", shape=(total,)); step = 1 << 26
        for a in range(0, total, step):
            y = own[a:a + step]; x = np.asarray(m[a:a + step]) | y; p = loc[a:a + step].astype(np.int64) * 48
            for s, who in subset.items():
                k = np.uint64(sum(bit[q] for q in who)); on = (y & k) != 0
                n[s] += np.bincount((p + np.bitwise_count(x & k))[on], minlength=48 * len(P)).reshape(len(P), 48)
        for s, who in subset.items():
            z = len(who); c = [range(z, z + 1), range(z // 2 + 1, z), range(z // 10 + 1, z // 2 + 1), range(1, z // 10 + 1)]
            for x, v in [("all", n[s].sum(0)), *(zip(P, n[s]) if z == 47 else ())]: print(s, name, how, x, v.sum(), *(sum(int(v[i]) for i in r) for r in c), int((v * np.arange(48)).sum() - v.sum()), sep="\t")
        print(name, how, "done", file=sys.stderr, flush=True)
