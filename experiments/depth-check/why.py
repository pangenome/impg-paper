#!/usr/bin/env python3
"""The aligned columns of one aligner that the other one lacks, by copies of the base in the other haplotype, by identity of the alignment around it, and by the first other run that has them (why.tsv of why.cpp),
and the pairs that minimap2 sens has and FastGA lacks, with those that each run of FastGA finds (seeds.tsv of seeds.py).
Usage: why.py RESULTS_DIR > why.md"""
import sys, collections
D = sys.argv[1]; I = ("95-100", "90-95", "85-90", "80-85", "70-80", "0-70"); N = {"0": "0", "1": "1", "2": "2", "3": "3 or more", "all": "all"}
read = lambda f: [l.rstrip("\n").split("\t") for l in open(f"{D}/{f}")]; head, *rows = read("why.tsv")
order = {"minimap2 sens, looked up in FastGA": ["raw", "raw.ext", "f2R", "f2S", "f10", "f50", "low", "none"], "FastGA alignments of the paper, looked up in minimap2 sens": ["sens", "sens.ext", "all.sens", "none"],
         "FastGA alignments of the paper, looked up in minimap2 asm20": ["asm20", "asm20.ext", "all.asm20", "sens", "none"]}
print("Names of the sets. raw: FastGA before the filter of impg align. sens, asm20, all.sens and all.asm20: minimap2. A name with .ext: the same alignments by extents, so the base faces a gap.\n"
      "Runs of FastGA in 07-why.sh. f2: -f2, one haplotype against all 48. f2R: -f2, all 48 against one haplotype. f2S: -f2 -S. f10: -f10. f50: -f50. low: -f50 -i.6 -c42. none: in no other set.")
assert {r[0] for r in rows} == set(order); lacks = {}; pc = lambda x, y: f"{100 * x / y:.1f}%" if y else "no column"
table = lambda h, rs: print("\n| " + " | ".join(h) + " |\n|" + "---|" * len(h), *("| " + " | ".join(map(str, r)) + " |" for r in rs), sep="\n")
for t, sets in order.items():
    n = collections.Counter(); pair = collections.Counter()
    for q, first, a, b, c, i, z in rows:
        if q == t:
            assert first in sets, first
            for k in (c, "all"):
                for j in (i, "all"): n[k, j, first] += int(z)
            pair[" and ".join(sorted((a, b))), first] += int(z)
    s = lambda k, j, fs=sets: sum(n[k, j, f] for f in fs); miss = sets[1:]; lacks[t] = {j: f"{s('all', j, miss):,} of {s('all', j):,} ({pc(s('all', j, miss), s('all', j))})" for j in (*I, "all")}
    print(f"\n### {t}\n\nEach cell: columns seen from both sides, and the share that `{sets[0]}` lacks, by alignments of the base to the haplotype (lines) and identity of the block (columns).")
    table(["copies", *I, "all"], [[N[k], *(f"{s(k, j):,}, {pc(s(k, j, miss), s(k, j))}" for j in (*I, "all"))] for k in N])
    print(f"\nThe columns that `{sets[0]}` lacks, by the first other set that has them.")
    table(["copies", "identity", *miss, "all"], [[N[k], w, *(f"{v:,} ({pc(v, sum(x))})" for v in x), f"{sum(x):,}"] for k in N for w, js in (("80 to 100%", I[:4]), ("below 80%", I[4:]), ("all", ("all",))) for x in [[sum(n[k, j, f] for j in js) for f in miss]]])
    print("\n" + "\n".join(f"- {q}: {(v := sum(pair[q, f] for f in sets)):,} columns, {(m := sum(pair[q, f] for f in miss)):,} missing ({pc(m, v)}), {pair[q, 'none']:,} in no other set" for q in dict.fromkeys(k[0] for k in pair)))
print("\n### Columns that an aligner lacks, by identity of the block"); table(["identity", *order], [[j, *(lacks[t][j] for t in order)] for j in (*I, "all")])
head, *rows = read("seeds.tsv"); T = collections.defaultdict(lambda: [0] * len(head[3:]))
for w, q, c, *v in rows:
    for k in {c, "2 or more" if c in ("2", "3 or more") else c, "all"}: T[w, q, k] = [a + int(b) for a, b in zip(T[w, q, k], v)]
print("\n### Pairs of base and sample, aligned columns, and those that each run of FastGA finds")
table(["haplotypes", "pairs in", "copies", "pairs", *head[4:]], [[*k, f"{v[0]:,}", *(f"{x:,} ({pc(x, v[0])})" for x in v[1:])] for k in sorted(T, key=lambda k: (k[1], k[0], k[2])) for v in [T[k]]])
