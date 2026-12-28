#!/usr/bin/env python3
"""Looks up the numbers of the README in results/: every number with a thousands separator, every percentage with decimals and every number with two decimals.
found: the number is in results/. For a percentage or a decimal, which can match by chance, a line of results/ must hold it together with another number of the same README line.
ratio: two numbers of the README line give the percentage. alone: a percentage that results/ holds, but not with another number of the line (we compare these and the whole percentages by eye).
other: a position, a time or a number of a log, with its source in OTHER.
Usage: check.py README.md RESULTS_DIR   (exit code 1 if a number has no source)"""
import sys, re, pathlib, collections
OTHER = {"159,370 178,270 8,958 25,210 113,975 88,765": "depth/paper.depth.tsv and impg depth -b", "139,039 144,998": "fig5/ty2.bed", "28,104.5 56,674.1 80,901.1 149,598": "log of 02-minimap2.sh", "810,119": "log of 04-masks.sh"}
other = {x.replace(",", "") for k in OTHER for x in k.split()}; count, bad, alone = collections.Counter(), [], []
number = lambda s: set(re.findall(r"\d+(?:\.\d+)?", re.sub(r"(?<=\d),(?=\d{3})", "", s))); at = collections.defaultdict(set)
for f in sorted(pathlib.Path(sys.argv[2]).iterdir()):
    if f.suffix in (".tsv", ".md", ".txt"):
        for i, l in enumerate(f.open()):
            for x in number(l): at[x].add((f.name, i))
for i, line in enumerate(open(sys.argv[1]), 1):
    line = re.sub(r"`[^`]*`", " ", line); big = [x.replace(",", "") for x in re.findall(r"(?<![\d.])\d{1,3}(?:,\d{3})+(?:\.\d+)?", line)]; dec = re.findall(r"(?<![\d.,])(?:\d+\.\d+(?=%)|\d+\.\d\d(?![\d.%]))", line)
    count["whole percentages", "not looked up"] += len(re.findall(r"(?<![\d.,])\d+%", line))
    for x in big: k = "found" if x in at else "other" if x in other else "missing"; count["with a thousands separator", k] += 1; bad += [(i, x)] * (k == "missing")
    for x in dec:
        d = len(x.split(".")[1]); near = any(at[x] & at[y] for y in {*big, *dec} - {x} if y in at) if x in at else False
        k = "found" if near else "ratio" if any(float(b) and f"{100 * float(a) / float(b):.{d}f}" == x for a in big for b in big) else "alone" if x in at else "missing"
        count["percentages and decimals", k] += 1; bad += [(i, x)] * (k == "missing"); alone += [(i, x)] * (k == "alone")
for k, n in sorted(count.items()): print(*k, n, sep="\t")
print("alone:", *(f"line {i} {x}," for i, x in alone))
for b in bad: print("no source: line", *b)
sys.exit(bool(bad))
