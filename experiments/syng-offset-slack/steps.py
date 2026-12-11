#!/usr/bin/env python3
"""Distance between consecutive syncmer starts (as impg indexes them: syncmers.c output, non-ACGT windows skipped), per haplotype.
Usage: steps.py FASTA DUMP_TSV OUT_PREFIX [ANNOT_BED:LABEL ...]
-> OUT_PREFIX.hist.tsv (haplotype, step_bp, count) and OUT_PREFIX.gt55.tsv: every step > 55 bp with its contig, the two syncmer starts,
non-ACGT bases in [first start, second start + 63) and, for each annotation BED (contig names as in the FASTA), the labels it overlaps."""
import sys, re, collections, bisect, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
fa, dump, out = sys.argv[1:4]; ann = [a.rsplit(":", 1) for a in sys.argv[4:]]; L = 63; MAXSTEP = 55
nonacgt = collections.defaultdict(list); name = None; buf = []
def flush():
    if name: nonacgt[name] = [(m.start(), m.end()) for m in re.finditer(r"[^ACGTacgt]+", "".join(buf))]
for l in open(fa):
    if l.startswith(">"): flush(); name = l[1:].split()[0]; buf = []
    else: buf.append(l.rstrip("\n"))
flush(); log(f"non-ACGT runs: {sum(map(len, nonacgt.values()))} in {len(nonacgt)} sequences")
A = []
for path, lab in ann:
    d = collections.defaultdict(list)
    for l in open(path):
        if l.startswith(("#", "track", "browser")): continue
        f = l.rstrip("\n").split("\t"); d[f[0]].append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else lab))
    for k in d: d[k].sort()
    A.append((lab, d)); log(f"{lab}: {sum(map(len, d.values()))} intervals from {path}")
def overlaps(iv, a, b):
    out = []
    for j in range(bisect.bisect_left(iv, (a - 10_000_000,)), len(iv)):  # annotation intervals are shorter than 10 Mb
        if iv[j][0] >= b: break
        if iv[j][1] > a: out.append(iv[j])
    return out
def nbad(c, a, b): return sum(max(0, min(e, b) - max(s, a)) for s, e in nonacgt.get(c, []) if s < b and e > a)
hist = collections.Counter(); big = []; prev = (None, None); n = 0
for l in open(dump):
    c, p = l.split("\t", 2)[:2]; p = int(p); n += 1
    if c == prev[0]:
        st = p - prev[1]; h = "#".join(c.split("#")[:2]); hist[h, st] += 1
        if st > MAXSTEP: big.append((c, prev[1], p, st))
    prev = (c, p)
log(f"{n} syncmers, {sum(hist.values())} steps, {len(big)} steps > {MAXSTEP} bp")
with open(out + ".hist.tsv", "w") as o:
    o.write("haplotype\tstep_bp\tcount\n" + "".join(f"{h}\t{s}\t{v}\n" for (h, s), v in sorted(hist.items())))
with open(out + ".gt55.tsv", "w") as o:
    o.write("contig\tstart1\tstart2\tstep_bp\tnonACGT_bp\t" + "\t".join(lab for lab, _ in A) + "\n")
    for c, a, b, st in big:
        labs = []
        for lab, d in A:
            labs.append(",".join(sorted({x[2] for x in overlaps(d.get(c, []), a, b + L)})) or ".")
        o.write(f"{c}\t{a}\t{b}\t{st}\t{nbad(c, a, b + L)}\t" + "\t".join(labs) + "\n")
log("done")
