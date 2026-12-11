#!/usr/bin/env python3
"""Ceiling of a gapped walk seed. For every forward ('+') 5-syncmer walk seed of the diag run that misses a haplotype at slack 0
(no impg hit on the tile's chromosome of that haplotype and no exact match on either strand), find the most seed syncmers (nodes) present on that chromosome of the haplotype,
in seed order, all on one relative strand, each consecutive kept pair at the query spacing +-8 bp (spacing summed over removed nodes);
extra target syncmers between them are allowed. Classes: 5 (all nodes, so a target syncmer was inserted or the spacing moved), 4, 3, <=2.
'exact' (fwd: same relative strand, rev: opposite) = 5 nodes at consecutive target ranks with exactly the query spacing (what the GBWT seed match needs); its agreement with impg's
slack-0 hits validates this script. Nodes with more than MAXOCC occurrences on the contig are not chained (counted as 'capped').
Usage: gapped.py WINDOWS_TSV DIAG_DIR GROUPS_TSV DUMP_TSV OUT_PREFIX   (DUMP_TSV: syncmers.c output of the indexed FASTA)
-> OUT_PREFIX.tsv (class, group, missed pairs, best 5/4/3/<=2, capped) and OUT_PREFIX.validation.tsv"""
import sys, re, collections, bisect, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
wtsv, ddir, gtsv, dump, out = sys.argv[1:6]; TOL = 8; W = 5; MAXOCC = 20000
G = dict(l.rstrip("\n").split("\t")[:2] for l in open(gtsv)); GR = list(dict.fromkeys(G.values()))
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2]); hap = lambda s: "#".join(s.split("#")[:2])
tiles = [(i, t[1], int(t[2]), int(t[3]), t[5] if len(t) > 5 else "all") for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
seeds = []  # (tile, tchr, class, qmin, qmax, set of contigs hit at slack 0)
for ti, tchr, ts, te, cl in tiles:
    seen = set()
    for l in open(f"{ddir}/{ti}.err"):
        if not l.startswith("SLACKDIAG\t+\t"): continue
        f = l.rstrip("\n").split("\t")
        if f[6] != "0": continue
        k = (int(f[2]), int(f[3]))
        if k in seen: continue
        seen.add(k); seeds.append((ti, tchr, cl, k[0], k[1], set(f[7].split(",")) if f[7] else set()))
log(f"{len(seeds)} forward seeds from {len(tiles)} tiles")
qcontigs = {t[1] for t in tiles}; Q = collections.defaultdict(list)  # query contig -> [(pos, hash, orient)]
lo = {t[1]: min(x[2] for x in tiles if x[1] == t[1]) for t in tiles}; hi = {t[1]: max(x[3] for x in tiles if x[1] == t[1]) for t in tiles}
for l in open(dump):
    c, p, o, h = l.rstrip("\n").split("\t")
    if c in qcontigs and lo[c] <= int(p) <= hi[c]: Q[c].append((int(p), h, o))
for c in Q: Q[c].sort()
seed_nodes = []; bad = 0
for s in seeds:
    q = Q[s[1]]; a = bisect.bisect_left(q, (s[3],)); b = bisect.bisect_right(q, (s[4], "~"))
    nodes = q[a:b]
    if len(nodes) != W: bad += 1; seed_nodes.append(None); continue
    seed_nodes.append(nodes)
if bad: log(f"{bad} seeds without exactly {W} query syncmers in the dump: skipped")
H = {n[1] for ns in seed_nodes if ns for n in ns}
log(f"{len(H)} distinct seed syncmers; scanning {dump} for their target occurrences")
occ = collections.defaultdict(lambda: collections.defaultdict(list))  # hash -> contig -> [(pos, orient, rank)]
rank = collections.Counter()
for l in open(dump):
    c, p, o, h = l.rstrip("\n").split("\t")
    r = rank[c]; rank[c] += 1
    if h in H and hap(c) in G: occ[h][c].append((int(p), o, r))
log("occurrences loaded")
def best_chain(nodes, contig):
    """Most nodes chained on one contig, both relative strands; also whether the exact GBWT-style match exists. Returns (best, exact, capped)."""
    lists = [occ[n[1]].get(contig, []) for n in nodes]
    if any(len(x) > MAXOCC for x in lists): return 0, set(), True
    best = 0; exact = set()
    for sense in (1, -1):
        P = []  # per node: sorted positions of occurrences on this relative strand, and rank by position
        for (qp, h, qo), lst in zip(nodes, lists):
            sel = sorted((p, r) for p, o, r in lst if (o == qo) == (sense == 1))
            P.append(sel)
        sc = [[1] * len(x) for x in P]
        for i in range(W):
            pos_i = [x[0] for x in P[i]]
            for j in range(i):
                dq = nodes[i][0] - nodes[j][0]; pos_j = [x[0] for x in P[j]]
                for a, (t, _) in enumerate(P[i]):
                    want = t - sense * dq; lo_ = bisect.bisect_left(pos_j, want - TOL); hi_ = bisect.bisect_right(pos_j, want + TOL)
                    for b in range(lo_, hi_): sc[i][a] = max(sc[i][a], sc[j][b] + 1)
            if sc[i]: best = max(best, max(sc[i]))
        # exact: consecutive ranks, exact spacing
        for t0, r0 in P[0]:
            ok = True
            for i in range(1, W):
                want = (t0 + sense * (nodes[i][0] - nodes[0][0]), r0 + sense * i)
                k = bisect.bisect_left(P[i], want)
                if k >= len(P[i]) or P[i][k] != want: ok = False; break
            if ok: exact.add(sense); break
    return best, exact, False
cnt = collections.Counter(); val = collections.Counter(); con = collections.defaultdict(set)
for c in rank: con[hap(c), chrom(c)].add(c)
for (ti, tchr, cl, qa, qb, hits), nodes in zip(seeds, seed_nodes):
    if nodes is None: continue
    for h, g in G.items():
        imp = any(hap(c) == h and chrom(c) == chrom(tchr) for c in hits)
        best = 0; exact = set(); capped = False
        for c in con[h, chrom(tchr)]:
            b, e, cp = best_chain(nodes, c); best = max(best, b); exact |= e; capped |= cp
        ex = "fwd+rev" if len(exact) == 2 else ("fwd" if 1 in exact else ("rev" if -1 in exact else "none"))
        val[g, imp, ex] += 1
        if imp or exact: continue  # found by impg, or exact on the opposite strand (found by the reverse seeds)
        k = "capped" if capped and best < W else (str(best) if best >= 3 else "le2")
        for x in {"all", cl}: cnt[x, g, "missed"] += 1; cnt[x, g, k] += 1
CL = ["all"] + sorted({t[4] for t in tiles} - {"all"})
with open(out + ".tsv", "w") as o:
    o.write("class\tgroup\tmissed_pairs\tbest_5\tbest_4\tbest_3\tbest_le2\tcapped\tfrac_ge4\tfrac_ge3\n")
    for x in CL:
        for g in GR:
            m = cnt[x, g, "missed"]
            if not m: continue
            f4 = (cnt[x, g, "5"] + cnt[x, g, "4"]) / m; f3 = f4 + cnt[x, g, "3"] / m
            row = [x, g, m, cnt[x, g, "5"], cnt[x, g, "4"], cnt[x, g, "3"], cnt[x, g, "le2"], cnt[x, g, "capped"], f"{f4:.4f}", f"{f3:.4f}"]
            o.write("\t".join(map(str, row)) + "\n"); log("\t".join(map(str, row)))
with open(out + ".validation.tsv", "w") as o:
    o.write("group\timpg_hit_slack0\tscript_exact_strand\tpairs\n" + "".join(f"{g}\t{i}\t{e}\t{v}\n" for (g, i, e), v in sorted(val.items())))
log("validation (group, impg hit, script exact, pairs): " + "; ".join(f"{k}={v}" for k, v in sorted(val.items())))
