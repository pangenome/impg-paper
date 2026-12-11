#!/usr/bin/env python3
"""Why do impg on TPA and impg on PAF give different BED rows? For every row only in one run, pair it with the row of the other run (same contig, strand,
overlapping) and, for each end that differs:
1. query the whole tile with -o paf in both runs and take the output line that makes that end; its other end on the tile is the boundary point t
   (the tile edge, or the end of an alignment record inside the tile);
2. query a +-W bp window around t in both runs and keep the line that reaches the BED coordinate at t;
3. compare the two lines' paths between their last common point before t and first common point after t: edit cost (X+I+D bases) of each, and the
   optimal edit distance of that window (DP), with the bases;
4. compare both lines with every record of the alignment file between the two sequences that covers t (the PAF has both A->B and B->A records), to tell
   which record each run used.
Cause, in this order: 'same path, projection differs' (both lines take the same path through t but end at different coordinates), 'different record'
(the TPA line follows another record than the PAF line), 'equal-cost alternative' (same record, TPA re-alignment picked another path of the same edit
cost), 'TPA path cheaper' (FastGA's path is not edit-optimal there), 'TPA path costlier' (would be a decoding bug).
Usage: tpa_vs_paf.py WINDOWS RUNS_DIR RUN_PAF RUN_TPA IMPG FASTA PAF_FILE PAF_ARGS TPA_ARGS OUT_TSV [W]   (PAF_ARGS / TPA_ARGS: -a/-i options, quoted)"""
import sys, re, subprocess, collections, datetime, shlex, functools
import numpy as np
def log(m): print(f"[{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
wtsv, rdir, ra, rb, impg, fa, paf_file, args_a, args_b, out = sys.argv[1:11]; W = int(sys.argv[11]) if len(sys.argv) > 11 else 300
FAI = {l.split("\t")[0]: tuple(int(x) for x in l.split("\t")[1:5]) for l in open(fa + ".fai")}
fh = open(fa, "rb")
def seq(c, s, e):
    n, off, lb, lw = FAI[c]; o = bytearray(); p = s
    while p < e:
        line, col = divmod(p, lb); k = min(e - p, lb - col); fh.seek(off + line * lw + col); o += fh.read(k); p += k
    return o.decode().upper()
RC = str.maketrans("ACGTN", "TGCAN")
tiles = [(i, t[1], int(t[2]), int(t[3])) for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
def bed(run, i): return {tuple(l.rstrip("\n").split("\t")[:6]) for l in open(f"{rdir}/{run}/{i}.bed")}
def query(args, c, s, e):
    cmd = [impg, "query", "-r", f"{c}:{s}-{e}", "-o", "paf", "-d", "0", "--sequence-files", fa, "-t", "1"] + shlex.split(args)
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode: sys.exit(f"impg failed ({p.returncode}): {' '.join(cmd)}\n{p.stderr[-2000:]}")
    return [l.split("\t") for l in p.stdout.splitlines()]
def walk(qs, qe, strand, ts, cg, invert=False, lo=None, hi=None):
    """Points (contig pos, tile pos) after each column and the ops, contig = PAF query unless invert (then the PAF target is the contig).
    With lo/hi, only the points whose tile pos lies in [lo, hi] (and the ops between them)."""
    q = qs if strand == "+" else qe; t = ts; keep = lambda t: lo is None or lo <= t <= hi
    runs = re.findall(r"(\d+)([=XIDM])", cg) if lo is None else parsed(cg)[0]
    if lo is not None:  # jump to the first run that ends at or after lo (cumulative tile and contig offsets per run)
        _, ct, cq = parsed(cg, invert); i0 = int(np.searchsorted(ct[1:], lo - ts, "left"))
        q += int(cq[i0]) if strand == "+" else -int(cq[i0]); t += int(ct[i0]); runs = runs[i0:]
    pts = [(q, t)] if keep(t) else []; ops = []
    for n, op in runs:
        if invert: op = {"I": "D", "D": "I"}.get(op, op)
        dq = op in "=XMI"; dt = op in "=XMD"; n = int(n)
        if lo is not None and dt and (t + n < lo or t > hi):  # skip whole runs outside the window
            q += (n if strand == "+" else -n) * dq; t += n; continue
        for _ in range(n):
            q += dq if strand == "+" else -dq; t += dt
            if keep(t):
                if pts: ops.append(op)
                pts.append((q, t))
        if lo is not None and t > hi: break
    return pts, ops
@functools.lru_cache(maxsize=None)
def parsed(cg, invert=False):
    """CIGAR runs and the tile and contig offset before each run (and after the last)."""
    runs = re.findall(r"(\d+)([=XIDM])", cg); n = np.array([int(x) for x, _ in runs], dtype=np.int64); o = np.array([op for _, op in runs])
    dt = np.isin(o, list("=XM" + ("I" if invert else "D"))); dq = np.isin(o, list("=XM" + ("D" if invert else "I")))
    return runs, np.concatenate([[0], np.cumsum(n * dt)]), np.concatenate([[0], np.cumsum(n * dq)])
def line_path(r): return walk(int(r[2]), int(r[3]), r[4], int(r[7]), next(x[5:] for x in r[12:] if x.startswith("cg:Z:")))
def at(P, t): return sorted({q for q, tt in P if tt == t})
def edit_dp(a, b):
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1): cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[-1]
cost = lambda o: sum(1 for z in o if z in "XID")
# 1. differing ends
cases = []
for i, c, s, e in tiles:
    A, B = bed(ra, i), bed(rb, i); oa, ob = sorted(A - B), sorted(B - A)
    if not oa and not ob: continue
    if len(oa) != len(ob): sys.exit(f"tile {c}:{s}-{e}: {len(oa)} rows only in {ra}, {len(ob)} only in {rb}")
    fa_, fb_ = query(args_a, c, s, e), query(args_b, c, s, e)
    for x in oa:
        m = [y for y in ob if y[0] == x[0] and int(y[1]) < int(x[2]) and int(x[1]) < int(y[2])]
        if len(m) != 1: sys.exit(f"tile {c}:{s}-{e}: {ra} row {x} pairs with {len(m)} {rb} rows: {m}")
        y = m[0]
        for side, xa, ya in (("start", int(x[1]), int(y[1])), ("end", int(x[2]), int(y[2]))):
            if xa == ya: continue
            col = 2 if side == "start" else 3
            # BED rows merge both strands; the line that makes this end has its own strand. Tile coordinate of the end: '+' start<->tile start, '-' start<->tile end
            tcol = lambda r: (7 if side == "start" else 8) if r[4] == "+" else (8 if side == "start" else 7)
            la = [r for r in fa_ if r[0] == x[0] and int(r[col]) == xa]; lb = [r for r in fb_ if r[0] == x[0] and int(r[col]) == ya]
            if not la or not lb: sys.exit(f"{c}:{s}-{e} {x[0]} {side}: no -o paf line ends at {xa} ({ra}: {len(la)}) or {ya} ({rb}: {len(lb)})")
            ta, tb = {(r[4], int(r[tcol(r)])) for r in la}, {(r[4], int(r[tcol(r)])) for r in lb}
            if ta != tb or len(ta) != 1: sys.exit(f"{c}:{s}-{e} {x[0]} {side}: boundary on the tile differs: {ra} {ta}, {rb} {tb}")
            strand, t = ta.pop()
            cases.append((f"{c}:{s}-{e}", c, s, e, x[0], strand, side, xa, ya, t))
log(f"{len(cases)} differing ends")
# 4. records of the alignment file between each pair of sequences
pairs = {(k[1], k[4]) for k in cases} | {(k[4], k[1]) for k in cases}
recs = collections.defaultdict(list)
with open(paf_file) as f:
    for n, l in enumerate(f, 1):
        a, b = l.split("\t", 6)[0], l.split("\t", 6)[5]
        if (a, b) in pairs:
            r = l.rstrip("\n").split("\t"); cg = next(x[5:] for x in r[12:] if x.startswith("cg:Z:"))
            if r[5] in {k[1] for k in cases}:  # tile sequence is the PAF target
                recs[r[5], r[0]].append((f"line {n} ({r[0]} -> {r[5]})", lambda lo, hi, r=r, cg=cg: walk(int(r[2]), int(r[3]), r[4], int(r[7]), cg, lo=lo, hi=hi), int(r[7]), int(r[8])))
            if r[0] in {k[1] for k in cases}:  # tile sequence is the PAF query: swap roles
                recs[r[0], r[5]].append((f"line {n} ({r[0]} -> {r[5]})", lambda lo, hi, r=r, cg=cg: swapped(r, cg, lo, hi), int(r[2]), int(r[3])))
def swapped(r, cg, lo, hi):
    """Path of a record whose query is the tile sequence, as (contig = PAF target, tile = PAF query) points, within tile [lo, hi]."""
    qs, qe, strand, ts, te = int(r[2]), int(r[3]), r[4], int(r[7]), int(r[8])
    if strand == "+": return walk(ts, te, "+", qs, cg, invert=True, lo=lo, hi=hi)
    # reverse strand: the record runs from the tile end backwards (tile offset u = qe - tile), so walk in offsets and flip to increasing tile order
    P, O = walk(ts, te, "+", 0, cg, invert=True, lo=qe - hi, hi=qe - lo)
    return [(q, qe - t) for q, t in P][::-1], O[::-1]
log(f"{sum(len(v) for v in recs.values())} records of {paf_file} between the {len(pairs) // 2} sequence pairs")
def follows(P, O, k, l, c, ctg, ta, tb):
    """Records of the alignment file whose path equals P between points k and l."""
    hit = []
    for name, mk, rs, re_ in recs[c, ctg]:
        if not (rs <= ta and tb <= re_): continue
        R, RO = mk(ta, tb); SR = {p: n for n, p in enumerate(R)}
        if P[k] in SR and P[l] in SR and RO[SR[P[k]]:SR[P[l]]] == O[k:l]: hit.append(name)
    return hit
rows = []
for tile, c, s, e, ctg, strand, side, xa, ya, t in cases:
    log(f"start {tile} {ctg} {strand} {side} t={t}"); res = []
    for w in (W, 10 * W, 100 * W):
        ws, we = max(0, t - w), min(FAI[c][0], t + w)
        pa = [line_path(r) for r in query(args_a, c, ws, we) if r[0] == ctg and r[4] == strand]
        pb = [line_path(r) for r in query(args_b, c, ws, we) if r[0] == ctg and r[4] == strand]
        A = [p for p in pa if xa in at(p[0], t)]; B = [p for p in pb if ya in at(p[0], t)]
        if not A or not B: sys.exit(f"{tile} {ctg} {side} t={t}: {len(A)} {ra} and {len(B)} {rb} window lines reach the BED coordinate")
        res = []
        for (P1, O1) in A:
            for (P2, O2) in B:
                S1 = {p: k for k, p in enumerate(P1)}; S2 = {p: k for k, p in enumerate(P2)}
                common = sorted((S1[p], S2[p]) for p in S1.keys() & S2.keys())
                before = [cp for cp in common if P1[cp[0]][1] < t]; after = [cp for cp in common if P1[cp[0]][1] > t]
                if before and after: res.append((P1, O1, P2, O2, before[-1], after[0]))
        if len(res) == len(A) * len(B): break
    if len(res) != len(A) * len(B): sys.exit(f"{tile} {ctg} {side} t={t}: no common points on both sides within {100 * W} bp")
    for P1, O1, P2, O2, (k1, k2), (l1, l2) in res:
        seg1, seg2 = O1[k1:l1], O2[k2:l2]; (qa, ta), (qb, tb) = P1[k1], P1[l1]
        tseq = seq(c, ta, tb); qseq = seq(ctg, min(qa, qb), max(qa, qb))
        if strand == "-": qseq = qseq.translate(RC)[::-1]
        opt = edit_dp(qseq, tseq) if len(qseq) * len(tseq) <= 4e7 else "NA"
        log(f"paths {ta}-{tb}: {len(seg1)} and {len(seg2)} ops, optimal {opt}")
        fa_rec, fb_rec = follows(P1, O1, k1, l1, c, ctg, ta, tb), follows(P2, O2, k2, l2, c, ctg, ta, tb)
        if seg1 == seg2: cause = "same path, projection differs"
        elif fa_rec and fb_rec and set(fa_rec).isdisjoint(fb_rec): cause = "different record"
        elif cost(seg2) == cost(seg1): cause = "equal-cost alternative"
        elif cost(seg2) < cost(seg1): cause = "TPA path cheaper (FastGA path not edit-optimal)"
        else: cause = "TPA path costlier (suspect)"
        rows.append([tile, ctg, strand, side, xa, ya, f"{c}:{t}", f"{len(A)}x{len(B)}", f"{ta}-{tb}", f"{min(qa, qb)}-{max(qa, qb)}", cost(seg1), cost(seg2), opt, cause,
                     ";".join(fa_rec) or "none", ";".join(fb_rec) or "none", "".join(seg1) if len(seg1) <= 200 else f"{len(seg1)} ops", "".join(seg2) if len(seg2) <= 200 else f"{len(seg2)} ops",
                     tseq if len(tseq) <= 200 else f"{len(tseq)} bp", qseq if len(qseq) <= 200 else f"{len(qseq)} bp"])
        log("\t".join(map(str, rows[-1][:16])))
hdr = ["tile", "contig", "strand", "row_side", "bed_paf", "bed_tpa", "boundary_on_tile", "lines_paf_x_tpa", "window_tile", "window_contig", "edit_cost_paf_path", "edit_cost_tpa_path",
       "optimal_edit", "cause", "records_paf_run_follows", "records_tpa_run_follows", "paf_ops", "tpa_ops", "tile_bases", "contig_bases"]
with open(out, "w") as o: o.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
log(f"{len(rows)} differing ends -> {out}; causes: {dict(collections.Counter(r[13] for r in rows))}")
