#!/usr/bin/env python3
"""kmers.cpp against a direct count on small sequences: 4 samples, one with two haplotypes, copies on the other strand, substitutions and N.
Usage: srun -p allnodes -w octopus02 -c 1 --mem 8G python3 -I kmers_test.py KMERS_PROGRAM OUT_DIR > kmers.test.tsv"""
import sys, random, subprocess, collections
import numpy as np
prog, D = sys.argv[1:3]; random.seed(1)
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA")); dna = lambda n: "".join(random.choices("ACGT", k=n)); mut = lambda s, p: "".join(random.choice("ACGT") if random.random() < p else c for c in s)
a = dna(1500); seqs = {"A#0#c": a + "N" * 7 + dna(300), "B#1#c": mut(a, 0.01), "B#2#c": rc(mut(a, 0.02)), "C#0#c": dna(200) + a[400:900] + dna(100), "C#0#d": rc(a[1000:1120]), "D#0#c": dna(400)}
with open(f"{D}/t.fa", "w") as fa, open(f"{D}/t.fa.fai", "w") as fai:
    for n, s in seqs.items():
        fa.write(f">{n}\n"); fai.write(f"{n}\t{len(s)}\t{fa.tell()}\t60\t61\n"); fa.writelines(s[i:i + 60] + "\n" for i in range(0, len(s), 60))
samples = sorted({n.split("#")[0] for n in seqs}); bit = lambda n: 1 << samples.index(n.split("#")[0])
print("k", "bases", "equal_bases", *(f"bases_with_{i}_samples" for i in range(5)), sep="\t")
for k in (11, 31, 101):
    subprocess.run(["rm", "-f", f"{D}/t.mask"], check=True); subprocess.run([prog, f"{D}/t.fa.fai", f"{D}/t.fa", str(k), f"{D}/t.mask"], check=True)
    word = lambda s, i: min(s[i:i + k], rc(s[i:i + k])); have, want = collections.Counter(), []
    for n, s in seqs.items():
        for i in range(len(s) - k + 1):
            if "N" not in s[i:i + k]: have[word(s, i)] |= bit(n)
    for n, s in seqs.items():
        v = [0] * len(s)
        for i in range(len(s) - k + 1):
            if "N" not in s[i:i + k]:
                for j in range(i, i + k): v[j] |= have[word(s, i)]
        want += v
    got = np.fromfile(f"{D}/t.mask", np.uint64); assert len(got) == len(want); print(k, len(want), int((got == np.array(want, np.uint64)).sum()), *np.bincount(np.bitwise_count(got), minlength=5), sep="\t")
