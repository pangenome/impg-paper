"""Why SYNG misses spanning pairs (truth spans, SYNG refine off does not), per pair, tuning half, cer42 haplotypes.
Kind (as syng-vs-paf-settings/09-causes.py, from the impg query -o bed intervals on the truth contig): none, split,
short_le50, short_gt50. Per pair: which single-option runs of 02-run.sh give an interval that overlaps the truth homolog
span (hit) and call the pair spanning (call), the PAF -d 20k hit, local identity (03-identity.sh: best minimap2 record of the
region on the truth contig overlapping the truth span; matches / alignment columns, and region bp aligned / region length),
and the distance of the truth span to its contig ends.
Cause of a none pair, first rule that holds: seed_filter (drop0 hits), min_chain (mca0 hits), walk_seed (walk3 or walk1
hits), extend_budget (eb5k hits), contig_edge (truth span within 1 kb of a contig end), paf_also_none (the PAF has no
interval either), no_shared_syncmer (no run, walk1 included, gives an interval: no exact syncmer of the region on the homolog).
The summary also counts the pairs SYNG calls (kind called), for their length and identity bins.
Usage: python3 -I 04-classify.py W S SPECIES_TSV FAI BASE_RUN PAF_RUN OUT_PREFIX LABEL=RUN...
"""
import sys, os, re, gzip
from collections import defaultdict, Counter
sys.path.insert(0, sys.argv[2] + "/scripts")
from svp import log, union, covered

W, S, species_tsv, fai, base_run, paf_run, out = sys.argv[1:8]
abl = dict(a.split("=", 1) for a in sys.argv[8:])
log(f"start classify: base {base_run}, PAF {paf_run}, ablations {abl}")
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species_tsv))
cer = {h for h, s in sp.items() if s == "Saccharomyces cerevisiae" and h != "S288C#0"}
assert len(cer) == 42
clen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{W}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
hap_of = lambda c: "#".join(c.split("#")[:2])
truth = {}
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "name" and f[1] in cer and f[2] == "1" and reg[f[0]]["half"] == "tuning":
        truth[(f[0], f[1])] = (f[3], int(f[4]), int(f[5]))
log(f"truth: {len(truth)} tuning cer42 spanning pairs")


def load(run):
    sup, iv = defaultdict(set), defaultdict(list)
    for l in open(f"{run}/r0.sup"):
        c, _, _, n = l.rstrip("\n").split("\t")[:4]
        sup[n].add(hap_of(c))
    for l in open(f"{run}/q.bed"):
        c, a, b, n = l.rstrip("\n").split("\t")[:4]
        iv[(n, c)].append((int(a), int(b)))
    return sup, {k: union(v) for k, v in iv.items()}


def hits(iv, n, c, s, e):
    return [x for x in iv.get((n, c), []) if x[0] < e and s < x[1]]


def kind(sup, iv, n, h, c, s, e):
    if h in sup[n]:
        return "called"
    hit = hits(iv, n, c, s, e)
    miss = (e - s) - covered(hit, s, e)
    return "none" if not hit else "split" if len(hit) > 1 else "short_le50" if miss <= 50 else "short_gt50"


ident = {}  # (region, hap) -> (identity, region fraction aligned)
for h in sorted(cer):
    for l in open(f"{W}/ident/{h}.paf"):
        f = l.rstrip("\n").split("\t")
        k = (f[0], h)
        if k not in truth or f[5] != truth[k][0] or not (int(f[7]) < truth[k][2] and truth[k][1] < int(f[8])):
            continue
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        ops = Counter()
        for n_, op in re.findall(r"(\d+)([=XID])", cg):
            ops[op] += int(n_)
        idy = ops["="] / sum(ops.values())
        frac = (int(f[3]) - int(f[2])) / int(f[1])
        if k not in ident or frac * idy > ident[k][1] * ident[k][0]:
            ident[k] = (idy, frac)
log(f"identity: {len(ident)} of {len(truth)} pairs have a minimap2 record on the truth contig over the truth span")

base, paf = load(base_run), load(paf_run)
runs = {lab: load(r) for lab, r in abl.items()}
labs = sorted(runs)
rows_out, cnt = [], Counter()
for (n, h), (c, s, e) in truth.items():
    k0 = kind(*base, n, h, c, s, e)
    r = reg[n]
    ab = {lab: (kind(*runs[lab], n, h, c, s, e)) for lab in labs}
    ahit = {lab: ab[lab] != "none" for lab in labs}
    paf_hit = bool(hits(paf[1], n, c, s, e))
    edge = min(s, clen[c] - e)
    idy, frac = ident.get((n, h), (float("nan"), 0.0))
    if k0 == "none":
        cause = ("seed_filter" if ahit["drop0"] else "min_chain" if ahit["mca0"] else
                 "walk_seed" if ahit["walk3"] or ahit["walk1"] else "extend_budget" if ahit["eb5k"] else
                 "contig_edge" if edge < 1000 else "paf_also_none" if not paf_hit else "no_shared_syncmer")
    else:
        cause = "-"
    L = int(r["length"])
    lbin = "<500" if L < 500 else "500-2k" if L < 2000 else "2k-10k" if L < 10000 else ">=10k"
    ibin = "none" if idy != idy else "<0.95" if idy < 0.95 else "0.95-0.98" if idy < 0.98 else "0.98-0.99" if idy < 0.99 else ">=0.99"
    cnt[(k0, cause, lbin, ibin)] += 1
    if k0 == "called":
        continue
    rows_out.append([n, h, r["class"], r["stratum"], str(L), c, str(s), str(e), k0, cause, f"{idy:.4f}", f"{frac:.3f}",
                     str(edge), str(int(paf_hit))] + [ab[lab] for lab in labs])
with gzip.open(f"{out}.pairs.tsv.gz", "wt") as fh:
    fh.write("\t".join(["name", "haplotype", "class", "stratum", "length", "truth_contig", "truth_start", "truth_end", "kind",
                        "cause", "identity", "aligned_frac", "contig_edge_bp", "paf_hit"] + [f"kind_{x}" for x in labs]) + "\n")
    for x in rows_out:
        fh.write("\t".join(x) + "\n")
with open(f"{out}.summary.tsv", "w") as fh:
    fh.write("kind\tcause\tlength_bin\tidentity_bin\tpairs\n")
    for k in sorted(cnt):
        fh.write("\t".join(k) + f"\t{cnt[k]}\n")
# each single-option run alone: how many base misses of each kind it turns into a call, into any interval
with open(f"{out}.ablation.tsv", "w") as fh:
    fh.write("kind\tpairs\t" + "\t".join(f"{x}_called\t{x}_hit\t{x}_full" for x in labs) + "\n")
    for k0 in ("none", "short_gt50", "short_le50", "split"):
        sel = [x for x in rows_out if x[8] == k0]
        col = 14
        vals = []
        for i, lab in enumerate(labs):
            ks = [x[col + i] for x in sel]
            vals += [sum(v == "called" for v in ks), sum(v != "none" for v in ks), sum(v in ("called", "short_le50") for v in ks)]
        fh.write(f"{k0}\t{len(sel)}\t" + "\t".join(map(str, vals)) + "\n")
tot = Counter(x[8] for x in rows_out)
log(f"base misses: {dict(tot)}; none causes: {dict(Counter(x[9] for x in rows_out if x[8] == 'none'))}")
log("end classify")
