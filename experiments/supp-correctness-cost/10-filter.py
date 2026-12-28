"""FastGA alignments before the filter of impg align: the homologs that come back, the reason for those that we still miss, and the cost (impg -d 25k).
OUT/filter.tsv, homologs of minimap2 asm20 ($W/homologs.tsv of 05-place.py) by haplotypes, half and stratum. found and missed: with the default filter. raw_found and raw_missed: without filter (paf.raw).
found_alone: of the found ones, those where the single alignments on the homolog ($W/pieces of 02-yeast.sh) cover every base of both ends, without another copy that -d joined. Reasons of the missed ones, from the same alignments: no_alignment (none in the haplotype), another_copy (none on a homolog. equal_copy, of these: minimap2 -P of 05-copies.sh aligns the region to that copy with at least as many matching bases as to the homolog, only for its regions and haplotypes), ends (those on the homolog leave out more than 10% of the first or of the last 1 kb of the region),
ends_90 (they cover at least 90% of both, the rule of the homologs, but not every base, the rule of impg refine), apart (they cover both, and -d 25k does not join them).
removed_on_homolog: of no_alignment, those with an alignment on the homolog before the filter. raw_absent: raw_no_alignment and raw_another_copy together. raw_absent_f2, _f10, _f50: of these, those that FastGA aligns on at least 90% of both ends with that limit on its seeds (09-seeds.sh, S288C against all haplotypes).
raw_found_second and raw_absent_second: of raw_found and of raw_absent, those with a second copy in the haplotype (one alignment of minimap2 -P outside the homolog, with matches at half of the bases of the region or more). "-": no minimap2 -P there.
back: missed with the default filter and found without, by the step that removes them: one_to_one (found when only the scaffold step runs), scaffold (found when only the 1:1 step runs), either (not found with only one of the steps, so each of the two removes them), both_together (found with each step alone).
OUT/filter-cost.tsv, medians of the three rounds of 09-filter-cost.sh: bytes of the PAF and of the index, time and memory, per region the intervals and bases that impg query returns (median, 90th percentile), the regions with the same intervals as with the default filter, and how many regions give half of the bases that a set adds to the default.
Usage: python3 -I 10-filter.py S W COST_TSV OUT_DIR   (S = syng-vs-paf-settings: regions, svp.py)"""
import csv, sys
from collections import Counter, defaultdict
from itertools import accumulate
from statistics import median, quantiles
S, W, cost, out = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import covered
hap = lambda c: "#".join(c.split("#")[:2])
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p))
SETS = ("paf", "paf.only1to1", "paf.onlyscaffold", "paf.raw"); SEEDS = ("f2", "f10", "f50")
reg = {f[0]: (f[2], int(f[5]), int(f[6])) for f in rd(f"{S}/regions/regions.tsv") if f[0] != "name"}
pieces = {s: defaultdict(list) for s in ("paf", "paf.raw", *(f"seeds.{f}" for f in SEEDS))}
for s, d in pieces.items():
    for f in rd(f"{W}/pieces/{s}.bedpe"): d[f[6], hap(f[0])].append((f[0], *map(int, (f[1], f[2], f[4], f[5]))))
copies, cer42 = defaultdict(list), [f[0] for f in rd(f"{W}/copies/haps.txt")]
for h in cer42:
    for f in rd(f"{W}/copies/{h}.paf"): copies[f[0], h].append((f[5], int(f[7]), int(f[8]), int(f[9])))
meet = lambda p, v: any(p[0] == q[0] and p[1] < q[2] and q[1] < p[2] for q in v)


def why(a_set, x, h, at):   # what the single alignments of a set say about a homolog
    _, s, e = reg[x]; f, v = min(e - s, 1000), pieces[a_set].get((x, h), []); on = defaultdict(list)
    for p in v:
        if meet(p, at): on[p[0]].append(p[3:])
    if not on:
        best = lambda w: max((p[3] for p in copies[x, h] if meet(p, w)), default=0)
        return ["another_copy"] + ["equal_copy"] * (best(v) >= best(at) > 0) if v else ["no_alignment"]
    c = max(min(covered(w, s, s + f), covered(w, e - f, e)) / f for w in on.values())
    return ["apart" if c == 1 else "ends_90" if c >= 0.9 else "ends"]


WHY = ("found", "found_alone", "missed", "no_alignment", "another_copy", "equal_copy", "ends", "ends_90", "apart")
KEYS = ("homologs", *WHY, "back", "one_to_one", "scaffold", "either", "both_together", *(f"raw_{k}" for k in WHY), "removed_on_homolog", "raw_absent", *(f"raw_absent_{f}" for f in SEEDS), "raw_found_second", "raw_absent_second")
n, seen = defaultdict(Counter), Counter()
for r in csv.DictReader(open(f"{W}/homologs.tsv"), delimiter="\t"):
    ok, one, sca, raw = (r[f"{s}.d25k"] == "found" for s in SETS); c = ["homologs"]; k = r["region"], r["haplotype"]
    at = [(p.rsplit(":", 1)[0], *map(int, p.rsplit(":", 1)[1].split("-"))) for p in r["places"].split(",")]
    if raw > ok: c += ["back", ("either", "one_to_one", "scaffold", "both_together")[2 * one + sca]]
    if why("paf", *k, at) == ["no_alignment"] and why("paf.raw", *k, at)[0] in ("ends", "ends_90", "apart"): c.append("removed_on_homolog")
    for good, s, p in ((ok, "paf", ""), (raw, "paf.raw", "raw_")):
        w = why(s, *k, at); w = ["found"] + ["found_alone"] * (w == ["apart"]) if good else ["missed", *w]; c += [p + y for y in w]; seen[c[-1], r["stratum"]] += 1
        absent = not good and w[1] in ("no_alignment", "another_copy")
        if p and absent: c += ["raw_absent"] + [f"raw_absent_{f}" for f in SEEDS if why(f"seeds.{f}", *k, at)[0] in ("ends_90", "apart")]
        if p and (good or absent) and any(2 * m[3] >= reg[k[0]][2] - reg[k[0]][1] and not meet(m, at) for m in copies[k]): c.append("raw_found_second" if good else "raw_absent_second")
        if w[-1] != "found_alone" and seen[c[-1], r["stratum"]] <= 2: print(c[-1], r["stratum"], k, reg[k[0]][1:], at, "single alignments", sorted(pieces[s].get(k, []))[:4], file=sys.stderr)
    for z in ("all", r["stratum"]): n[r["haplotypes"], r["half"], z].update(c)
with open(f"{out}/filter.tsv", "w") as o:
    o.write("haplotypes\thalf\tstratum\t" + "\t".join(KEYS) + "\n")
    for k, c in sorted(n.items()): o.write("\t".join((*k, *("-" if y.endswith(("equal_copy", "_second")) and k[:2] != ("cer42", "holdout") else str(c[y]) for y in KEYS))) + "\n")
q = {}
for s in SETS:
    q[s] = defaultdict(set)
    for f in rd(f"{W}/runs/{s}.d25k/q.bed"): q[s][f[3]].add((f[0], int(f[1]), int(f[2])))
rounds = defaultdict(list)
for r in csv.DictReader(open(cost), delimiter="\t"): rounds[r["set"], r["step"]].append(r)
with open(f"{out}/filter-cost.tsv", "w") as o:
    o.write("set\tstep\tthreads\twall_s\tcpu_s\tpeak_kib\tbytes\tregions\tintervals\tintervals_median\tintervals_p90\tbases_median\tbases_p90\tregions_same_as_default\tregions_half_of_added\n")
    for s in SETS:
        o.write(f"{s}\talignments" + "\t-" * 4 + f"\t{rounds[s, 'index'][0]['paf_bytes']}" + "\t-" * 8 + "\n")
        for step in ("index", *(f"query.{z}" for z in ("all", "unique", "ty", "subtelomere"))):
            v = rounds[s, step]; assert len(v) == 3 and len({x["md5"] for x in v}) == 1, (s, step)
            m = f"{s}\t{step}\t{v[0]['threads']}\t{median(float(x['wall_s']) for x in v):.2f}\t{median(float(x['user_s']) + float(x['system_s']) for x in v):.2f}\t{median(int(x['peak_kib']) for x in v)}"
            if step == "index": o.write(f"{m}\t{v[0]['index_bytes']}" + "\t-" * 8 + "\n"); continue
            xs = [x for x in reg if step in ("query.all", f"query.{reg[x][0]}")]; k = [len(q[s][x]) for x in xs]; b, first = ([sum(z - y for _, y, z in q[a][x]) for x in xs] for a in (s, "paf"))
            added = sorted((i - j for i, j in zip(b, first)), reverse=True)
            assert sum(k) == int(v[0]["rows"]), (s, step, sum(k), v[0]["rows"])
            p = lambda w: f"{median(w):.0f}\t{quantiles(w, n=10, method='inclusive')[8]:.0f}"
            o.write(f"{m}\t-\t{len(xs)}\t{sum(k)}\t{p(k)}\t{p(b)}\t{sum(q[s][x] == q['paf'][x] for x in xs)}\t{sum(2 * i < sum(added) for i in accumulate(added)) + (s != 'paf')}\n")
print("done", dict(seen), file=sys.stderr)
