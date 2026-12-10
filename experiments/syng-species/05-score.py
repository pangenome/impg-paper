#!/usr/bin/env python3
"""Score syng query outputs of the 129 S288C#0 tiles against impg on the FastGA PAF.
Usage: 05-score.py WINDOWS_TSV FASTGA_BED_DIR OUT_PREFIX SETTING_DIR...   (SETTING_DIR/<tile>.bed; SETTING_DIR.done from 04-query.sh; ref=DIR for a row set without timing)
Per setting and haplotype, on the tile's chromosome (name without a trailing _N contig suffix):
  rows_bp: sum of row lengths (as experiments/window-offtarget/classify.py), union_bp: union of rows per tile,
  fastga_bp: union of FastGA rows, recall = |syng union & FastGA union| / FastGA union, outside_fastga_bp = syng union not in FastGA.
other_chr_bp: sum of row lengths on other chromosomes, all haplotypes. self rows (S288C#0 overlapping the tile) are excluded everywhere.
Writes OUT_PREFIX.settings.tsv and OUT_PREFIX.haps.tsv."""
import sys, re, os, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
wtsv, fdir, out = sys.argv[1:4]; dirs = sys.argv[4:]
SP = {"S288C#0": "cer", "ABA#0": "cer", "AIC#0": "cer", "CIH#1": "cer", "AIS#1": "cer", "AIS#2": "cer",
      "CBS432#0": "par", "YPS138#0": "par", "CR85#0": "kud", "IFO1802#0": "kud", "ZP591#0": "kud"}
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2]); hap = lambda s: "#".join(s.split("#")[:2])
tiles = [(i, t[1], int(t[2]), int(t[3])) for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
def union(iv):
    res = []
    for a, b in sorted(iv):
        if res and a <= res[-1][1]: res[-1][1] = max(res[-1][1], b)
        else: res.append([a, b])
    return res
def inter(A, B):
    i = j = s = 0
    while i < len(A) and j < len(B):
        s += max(0, min(A[i][1], B[j][1]) - max(A[i][0], B[j][0]))
        if A[i][1] < B[j][1]: i += 1
        else: j += 1
    return s
def read(f, tchr, ts, te):
    same = collections.defaultdict(list); other = 0; n = 0
    for l in open(f):
        t, a, b = l.split("\t")[:3]; a, b = int(a), int(b); n += 1
        if t == tchr and a < te and b > ts: continue
        if chrom(t) == chrom(tchr): same[hap(t), t].append((a, b))
        else: other += b - a
    return same, other, n
F = {ti: read(f"{fdir}/{ti}.bed", tchr, ts, te)[0] for (ti, tchr, ts, te) in tiles}
so = open(out + ".settings.tsv", "w"); ho = open(out + ".haps.tsv", "w")
so.write("setting\toptions\tindex\trows\twall_s\tsum_query_s\tmax_rss_kb\tcer_recall\tpar_recall\tkud_recall\tnoncer_rows_bp\tnoncer_union_bp\tnoncer_fastga_bp\tnoncer_found_fastga_bp\tnoncer_outside_fastga_bp\tother_chr_bp\n")
ho.write("setting\thaplotype\tspecies\trows_bp\tunion_bp\tfastga_bp\tfound_fastga_bp\trecall\toutside_fastga_bp\n")
for d in dirs:
    ref = d.startswith("ref="); d = d[4:] if ref else d  # ref=DIR: a reference row set (e.g. wfmash) without a .done timing file
    name = ("ref_" if ref else "") + os.path.basename(d.rstrip("/"))
    meta = {k: "NA" for k in ("options", "index", "wall_s", "sum_elapsed_s", "max_rss_kb")} if ref else dict(l.rstrip("\n").split("\t", 1) for l in open(d.rstrip("/") + ".done"))
    C = collections.defaultdict(collections.Counter); other = 0; rows = 0
    for (ti, tchr, ts, te) in tiles:
        same, oth, n = read(f"{d}/{ti}.bed", tchr, ts, te); other += oth; rows += n
        for key in set(same) | set(F[ti]):
            h = key[0]; A = union(same.get(key, [])); B = union(F[ti].get(key, []))
            c = C[h]; c["rows_bp"] += sum(b - a for a, b in same.get(key, [])); c["union_bp"] += sum(b - a for a, b in A)
            c["fastga_bp"] += sum(b - a for a, b in B); x = inter(A, B); c["found"] += x; c["outside"] += sum(b - a for a, b in A) - x
    for h in SP:
        if h == "S288C#0": continue
        c = C[h]; ho.write(f"{name}\t{h}\t{SP[h]}\t{c['rows_bp']}\t{c['union_bp']}\t{c['fastga_bp']}\t{c['found']}\t{c['found']/max(c['fastga_bp'],1):.4f}\t{c['outside']}\n")
    agg = lambda sp, k: sum(C[h][k] for h in SP if SP[h] == sp and h != "S288C#0")
    rec = {sp: agg(sp, "found") / agg(sp, "fastga_bp") for sp in ("cer", "par", "kud")}
    nc = lambda k: agg("par", k) + agg("kud", k)
    row = (f"{name}\t{meta['options']}\t{meta['index']}\t{rows}\t{meta['wall_s']}\t{meta['sum_elapsed_s']}\t{meta['max_rss_kb']}\t{rec['cer']:.4f}\t{rec['par']:.4f}\t{rec['kud']:.4f}\t"
           f"{nc('rows_bp')}\t{nc('union_bp')}\t{nc('fastga_bp')}\t{nc('found')}\t{nc('outside')}\t{other}")
    so.write(row + "\n"); log(row)
log("done")
