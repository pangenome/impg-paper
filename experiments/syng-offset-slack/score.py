#!/usr/bin/env python3
"""Score tile queries (SYNG or alignments) against a truth run (impg on the PAF), per target group and per tile class.
Usage: score.py WINDOWS_TSV FAI GROUPS_TSV TRUTH_RUN OUT_TSV RUNS_DIR RUN...
  WINDOWS_TSV: region, contig, start, end, 'tile', [class]; GROUPS_TSV: haplotype <TAB> group; rows on other haplotypes are ignored (truth too).
  RUNS_DIR/RUN/<tile>.bed and RUNS_DIR/RUN.done from query.sh; TRUTH_RUN is one of the runs in RUNS_DIR.
Per tile and target contig: union of rows; on the tile's own contig the tile is subtracted (as experiments/syng-chain-gap/analyze.py).
same chromosome = target chromosome equals the tile's (PanSN third field, trailing _N contig suffix dropped).
recall_<group> = |run & truth| / |truth| on same-chromosome bp; outside_truth = same-chromosome union bp not in the truth.
Noise (experiments/window-offtarget/classify.py): other_chr = sum of row lengths on other chromosomes; other_end = rows within 25 kb of a sequence end;
other_internal = the rest. index_bytes: the -a file (SYNG: all PREFIX.* files) plus .idx and the -i index if given. Rows: class 'all' and each tile class."""
import sys, re, os, glob, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
wtsv, fai, gtsv, truth_run, out, rdir = sys.argv[1:7]; runs = sys.argv[7:]
G = dict(l.rstrip("\n").split("\t")[:2] for l in open(gtsv)); GR = list(dict.fromkeys(G.values()))
LEN = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}; END = 25000
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2]); hap = lambda s: "#".join(s.split("#")[:2])
tiles = [(i, t[1], int(t[2]), int(t[3]), t[5] if len(t) > 5 else "all") for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
CL = ["all"] + sorted({t[4] for t in tiles} - {"all"})
log(f"{len(tiles)} tiles, classes {CL}, groups {GR}")
def union(iv):
    res = []
    for a, b in sorted(iv):
        if res and a <= res[-1][1]: res[-1][1] = max(res[-1][1], b)
        else: res.append([a, b])
    return res
def subtract(iv, a, b):
    o = []
    for s, e in iv:
        if e <= a or s >= b: o.append([s, e]); continue
        if s < a: o.append([s, a])
        if e > b: o.append([b, e])
    return o
def inter(A, B):
    i = j = s = 0
    while i < len(A) and j < len(B):
        s += max(0, min(A[i][1], B[j][1]) - max(A[i][0], B[j][0]))
        if A[i][1] < B[j][1]: i += 1
        else: j += 1
    return s
L = lambda iv: sum(e - s for s, e in iv)
def load(d, tile):
    ti, tchr, ts, te, _ = tile; by = collections.defaultdict(list); noise = collections.Counter(); n = 0
    for l in open(f"{d}/{ti}.bed"):
        c, s, e = l.split("\t")[:3]; s, e = int(s), int(e)
        if c not in LEN: sys.exit(f"{d}/{ti}.bed: contig {c} not in {fai}")
        if hap(c) not in G: continue
        n += 1
        if chrom(c) == chrom(tchr): by[c].append((s, e)); continue
        noise["other_chr"] += e - s; noise["other_end" if min(s, LEN[c] - e) <= END else "other_internal"] += e - s
    return {c: (subtract(union(v), ts, te) if c == tchr else union(v)) for c, v in by.items()}, noise, n
def index_bytes(opts):
    a = opts.split(); size = 0
    p = a[a.index("-a") + 1]
    if p.endswith(".syng"): size += sum(os.path.getsize(f) for f in glob.glob(p + ".*"))
    else: size += os.path.getsize(p) + (os.path.getsize(p + ".idx") if os.path.exists(p + ".idx") else 0)
    if "-i" in a: size += os.path.getsize(a[a.index("-i") + 1])
    return size
T = [load(f"{rdir}/{truth_run}", t)[0] for t in tiles]
cols = ["run", "class", "tiles", "rows"] + [f"recall_{g}" for g in GR] + [f"truth_Mb_{g}" for g in GR] + ["same_chr_Mb", "outside_truth_Mb", "other_chr_Mb", "other_end_Mb", "other_internal_Mb",
        "sum_query_s", "max_query_s", "sum_user_s", "max_user_s", "max_rss_MB", "wall_s", "index_bytes", "load1", "concurrent", "options"]
with open(out, "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in runs:
        meta = dict(l.rstrip("\n").split("\t", 1) for l in open(f"{rdir}/{r}.done"))
        st = {s[0]: s for s in (l.rstrip("\n").split("\t") for l in open(f"{rdir}/{r}/stats.tsv"))}
        acc = collections.defaultdict(collections.Counter)
        for k, tile in enumerate(tiles):
            A, nz, n = load(f"{rdir}/{r}", tile); B = T[k]; s = st[f"tile:{tile[0]}"]
            for cl in ("all", tile[4]) if tile[4] != "all" else ("all",):
                a_ = acc[cl]; a_.update(nz); a_["rows"] += n; a_["tiles"] += 1; a_["q_s"] += float(s[2]); a_["q_max"] = max(a_["q_max"], float(s[2])); a_["u_s"] += float(s[3]); a_["u_max"] = max(a_["u_max"], float(s[3])); a_["rss"] = max(a_["rss"], int(s[5]))
                for c in set(A) | set(B):
                    g = G[hap(c)]; x = inter(A.get(c, []), B.get(c, []))
                    a_[g, "t"] += L(B.get(c, [])); a_[g, "x"] += x; a_["m"] += L(A.get(c, [])); a_["out"] += L(A.get(c, [])) - x
        ib = index_bytes(meta["options"])
        for cl in CL:
            a_ = acc[cl]
            row = [r, cl, a_["tiles"], a_["rows"]] + [f"{a_[g,'x']/a_[g,'t']:.4f}" if a_[g, "t"] else "nan" for g in GR] + [f"{a_[g,'t']/1e6:.3f}" for g in GR] + \
                  [f"{a_['m']/1e6:.3f}", f"{a_['out']/1e6:.3f}"] + [f"{a_[k]/1e6:.3f}" for k in ("other_chr", "other_end", "other_internal")] + \
                  [f"{a_['q_s']:.1f}", f"{a_['q_max']:.2f}", f"{a_['u_s']:.1f}", f"{a_['u_max']:.2f}", f"{a_['rss']/1024:.1f}", f"{float(meta['wall_s']):.1f}" if cl == "all" else "NA", ib, meta["load1"], meta.get("concurrent", "no"), meta["options"]]
            o.write("\t".join(map(str, row)) + "\n"); log("\t".join(map(str, row[:-1])))
log("done")
