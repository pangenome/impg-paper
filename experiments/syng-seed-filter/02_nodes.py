#!/usr/bin/env python3
"""Exact syncmer node occurrence counts and S288C#0 syncmer start positions from a raw syng GFA.

Usage: 02_nodes.py RAW_GFA N_SYNCMER_NODES FASTA REF_PREFIX OUTDIR

Raw GFA (impg syng2gfa --gfa-mode raw, no --sequence-files): S lines 1..N are syncmer nodes (63 bp),
ids > N are gap segments (N runs whose length equals the gap length). Every forward path is one P line.
count_total(node) = steps on node over all P lines, both orientations.
S288C positions: a prefix gap of length g puts the first syncmer at g; after a syncmer at p, a gap of
length g puts the next syncmer at p + 63 + g; two adjacent syncmers are 1..63 bp apart, and the next
syncmer starts at the first exact match of its oriented sequence in [p+1, p+63]. Every placement is
checked against the FASTA, and the path must end exactly at the sequence length. Any failure raises.
"""
import sys, os, time, gzip

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

gfa, n_nodes, fasta, ref_prefix, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
log(f"inputs gfa={gfa} n_nodes={n_nodes} fasta={fasta} ref_prefix={ref_prefix} outdir={outdir}")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s):
    return s.translate(COMP)[::-1]

log("read FASTA reference sequences")
ref = {}
name = None
with open(fasta) as f:
    for line in f:
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name.startswith(ref_prefix):
                ref[name] = []
        elif name in ref:
            ref[name].append(line.strip().upper())
ref = {k: "".join(v) for k, v in ref.items()}
log(f"reference sequences: {len(ref)}, {sum(map(len, ref.values()))} bp")

seqs = [None] * (n_nodes + 1)
gap_len = {}
paths = []
counts = [0] * (n_nodes + 1)
fwd = [0] * (n_nodes + 1)
hapmask = [0] * (n_nodes + 1)
haps = []
ref_paths = {}
log("parse GFA")
with open(gfa) as f:
    for line in f:
        t = line[0]
        if t == "S":
            _, sid, s = line.rstrip("\n").split("\t")[:3]
            i = int(sid)
            if i <= n_nodes:
                if len(s) != 63:
                    raise SystemExit(f"syncmer segment {i} has length {len(s)}, expected 63")
                seqs[i] = s
            else:
                gap_len[i] = len(s)
        elif t == "P":
            _, pname, steps = line.rstrip("\n").split("\t")[:3]
            hap = "#".join(pname.split("#")[:2])
            if hap not in haps:
                haps.append(hap)
            bit = 1 << haps.index(hap)
            parsed = []
            for st in steps.split(","):
                i = int(st[:-1])
                o = st[-1]
                if i <= n_nodes:
                    counts[i] += 1
                    if o == "+":
                        fwd[i] += 1
                    hapmask[i] |= bit
                parsed.append((i, o))
            if pname.startswith(ref_prefix):
                if pname in ref_paths:
                    raise SystemExit(f"path {pname} appears twice")
                ref_paths[pname] = parsed
            paths.append(pname)
missing = sum(1 for i in range(1, n_nodes + 1) if seqs[i] is None)
if missing:
    raise SystemExit(f"{missing} syncmer segments missing")
log(f"paths={len(paths)} haplotypes={len(haps)} ({','.join(haps)}) gap_segments={len(gap_len)} syncmer_steps={sum(counts)} nodes_with_zero_steps={sum(1 for i in range(1, n_nodes + 1) if counts[i] == 0)}")
if set(ref_paths) != set(ref):
    raise SystemExit(f"reference paths {sorted(ref_paths)} != FASTA sequences {sorted(ref)}")

os.makedirs(outdir, exist_ok=True)
with open(f"{outdir}/haplotypes.txt", "w") as o:
    o.write("\n".join(haps) + "\n")
with open(f"{outdir}/node_counts.tsv", "w") as o:
    o.write("node\tcount_total\tcount_plus\tcount_minus\tn_haplotypes\n")
    for i in range(1, n_nodes + 1):
        o.write(f"{i}\t{counts[i]}\t{fwd[i]}\t{counts[i] - fwd[i]}\t{bin(hapmask[i]).count('1')}\n")
log("wrote node_counts.tsv")

n_gap_placed = n_adj = 0
with open(f"{outdir}/ref_syncmers.tsv", "w") as o:
    o.write("chrom\tpos\tsigned_node\n")
    for pname in sorted(ref_paths):
        chrom = ref[pname]
        pos = None
        pending_gap = 0
        n_syn = 0
        for i, ori in ref_paths[pname]:
            if i > n_nodes:
                if ori != "+":
                    raise SystemExit(f"{pname}: gap {i} with orientation {ori}")
                pending_gap += gap_len[i]
                continue
            s = seqs[i] if ori == "+" else rc(seqs[i])
            if pos is None:
                p = pending_gap
                n_gap_placed += 1
            elif pending_gap > 0:
                p = pos + 63 + pending_gap
                n_gap_placed += 1
            else:
                p = chrom.find(s, pos + 1, pos + 63 + 63)
                if p < 0 or p > pos + 63:
                    raise SystemExit(f"{pname}: node {i}{ori} not found within 63 bp after {pos}")
                n_adj += 1
            if chrom[p:p + 63] != s:
                raise SystemExit(f"{pname}: node {i}{ori} does not match FASTA at {p}")
            o.write(f"{pname}\t{p}\t{i if ori == '+' else -i}\n")
            pos = p
            pending_gap = 0
            n_syn += 1
        end = pos + 63 + pending_gap
        if end != len(chrom):
            raise SystemExit(f"{pname}: path ends at {end}, sequence length {len(chrom)}")
        log(f"{pname}: {n_syn} syncmers placed, path end {end} == length {len(chrom)}")
log(f"placed after gap={n_gap_placed} adjacent={n_adj}; wrote ref_syncmers.tsv")
