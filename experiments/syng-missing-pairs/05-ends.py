"""Where SYNG cuts the ends of short intervals (truth spans, one SYNG interval misses > 50 bp of the truth homolog span), tuning
half, cer42. Input: the DEBUGENDS lines that a debug build of impg 9d150ec (06-ends.sh) prints per realigned chain in
refine_ends_only (src/syng_transitive.rs): anchors, outermost anchors, query gaps from them to the region edges, realigned
target ends (None: BiWFA gave no alignment) and neighbor chain bounds.
Per short pair and short side (left or right on the target), the chain whose reconstructed end is the outermost on that side,
and its mechanism, first that holds: no_chain (no realigned chain, a single-anchor chain projects linearly inside its anchors),
gap_over_budget (query gap from the outermost anchor to the region edge > extend budget 1000 bp: BiWFA aligns only the 1000 bp
next to the anchor), realign_failed (BiWFA gave no alignment: the end stays at the anchor), neighbor_bound (the end equals
the neighbor chain bound), realign_short (BiWFA reached the region edge on the query but ends inside the truth span).
Usage: python3 -I 05-ends.py W S SPECIES_TSV BASE_RUN DEBUG_ERR OUT_PREFIX
"""
import sys, re, gzip
from collections import defaultdict, Counter
sys.path.insert(0, sys.argv[2] + "/scripts")
from svp import log, union, covered

W, S, species_tsv, base_run, dbg, out = sys.argv[1:7]
EB, SL = 1000, 63
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
cer = {h for h, s in sp.items() if s == "Saccharomyces cerevisiae" and h != "S288C#0"}
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{W}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
hap_of = lambda c: "#".join(c.split("#")[:2])
sup, iv = defaultdict(set), defaultdict(list)
for l in open(f"{base_run}/r0.sup"):
    c, _, _, n = l.rstrip("\n").split("\t")[:4]
    sup[n].add(hap_of(c))
for l in open(f"{base_run}/q.bed"):
    c, a, b, n = l.rstrip("\n").split("\t")[:4]
    iv[(n, c)].append((int(a), int(b)))
short = {}
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "name" or f[1] not in cer or f[2] != "1" or reg[f[0]]["half"] != "tuning" or f[1] in sup[f[0]]:
        continue
    c, s, e = f[3], int(f[4]), int(f[5])
    hit = [x for x in union(iv.get((f[0], c), [])) if x[0] < e and s < x[1]]
    if len(hit) == 1 and (e - s) - covered(hit, s, e) > 50:
        short[(f[0], c)] = (f[1], s, e, hit[0])
log(f"short_gt50 pairs: {len(short)}")
pat = re.compile(r"DEBUGENDS (\S+) ([+-]) n=(\d+) first=\((\d+),(\d+)\) last=\((\d+),(\d+)\) qreg=(\d+)-(\d+) backgap=(\d+) "
                 r"fwdgap=(\d+) back=(None|Some\((\d+)\)) fwd=(None|Some\((\d+)\)) prev=(\d+) next=(\d+) hit=(\d+)-(\d+)")
chains = defaultdict(list)
nl = 0
for l in open(dbg):
    m = pat.search(l)
    if not m:
        continue
    nl += 1
    g = m.groups()
    qs, qe = int(g[7]), int(g[8])
    chains[(g[0], qs, qe)].append(g)
log(f"DEBUGENDS lines: {nl}")
rows_out, cnt = [], Counter()
for (n, c), (h, s, e, (a, b)) in short.items():
    r = reg[n]
    for side, miss in (("left", a - s), ("right", e - b)):
        if miss <= 25:
            continue
        cand = []
        for g in chains.get((c, int(r["start"]), int(r["end"])), []):
            strand, af_t, al_t = g[1], int(g[4]), int(g[6])
            back = int(g[12]) if g[12] else None
            fwd = int(g[14]) if g[14] else None
            if strand == "+":
                ts, te = (back if back is not None else af_t), (fwd if fwd is not None else al_t + SL)
                gap, res, bound = (int(g[9]), back, int(g[15])) if side == "left" else (int(g[10]), fwd, int(g[16]))
            else:
                ts, te = (fwd if fwd is not None else al_t), (back if back is not None else af_t + SL)
                gap, res, bound = (int(g[10]), fwd, int(g[15])) if side == "left" else (int(g[9]), back, int(g[16]))
            if te > s and ts < e:
                cand.append((ts if side == "left" else -te, gap, res, bound, ts, te, strand, int(g[2])))
        if not cand:
            mech = "no_chain"
            gap = "-"
        else:
            _, gap, res, bound, ts, te, strand, na = min(cand)
            mech = ("gap_over_budget" if gap > EB else "realign_failed" if res is None and gap >= 64 else
                    "neighbor_bound" if res is not None and res == bound else "realign_short")
        lbin = "<500" if int(r["length"]) < 500 else "500-2k" if int(r["length"]) < 2000 else "2k-10k" if int(r["length"]) < 10000 else ">=10k"
        cnt[(side, mech, lbin)] += 1
        rows_out.append([n, h, c, str(s), str(e), str(a), str(b), side, str(miss), mech, str(gap)])
with gzip.open(f"{out}.sides.tsv.gz", "wt") as fh:
    fh.write("name\thaplotype\ttruth_contig\ttruth_start\ttruth_end\tsyng_start\tsyng_end\tside\tmissing_bp\tmechanism\tquery_gap\n")
    for x in rows_out:
        fh.write("\t".join(x) + "\n")
with open(f"{out}.summary.tsv", "w") as fh:
    fh.write("side\tmechanism\tlength_bin\tsides\n")
    for k in sorted(cnt):
        fh.write("\t".join(k) + f"\t{cnt[k]}\n")
log(f"short sides: {len(rows_out)}; mechanisms: {dict(Counter(x[9] for x in rows_out))}")
log("end ends")
