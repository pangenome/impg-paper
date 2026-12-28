"""Homologs that we find with impg, by place (panel a): an interval of impg refine that covers both ends of the region must overlap a homolog. A name in the list is not enough, because the interval can lie on another copy.
Homologs: the rule of experiments/syng-vs-paf-settings/03-truth.py, with every contig and strand that meets it (truth.tsv keeps the best one). One row per aligner that gives the homologs, finished run of 02-yeast.sh, haplotypes (cer42: the other S. cerevisiae, other5: S. paradoxus, S. kudriavzevii and S. eubayanus), half and stratum.
homologs = found + elsewhere (refine lists the haplotype, no interval on a homolog) + nothing (impg query has no interval in the haplotype) + part (an interval on a homolog does not reach both ends) + other (intervals, none on a homolog).
gained: found here and not with the default filter of impg align at the same -d. lost: the reverse.
Usage: python3 -I 05-place.py S W SPECIES_TSV OUT_TSV NAME=PAF_DIR...   (S = syng-vs-paf-settings. NAME wfmash: all records, that PAF marks no primary ones. Also writes $W/homologs.tsv for 10-filter.py: each homolog of minimap2 asm20 with its places and its class in each run)"""
import glob, os, sys
from collections import Counter, defaultdict
S, W, species, out, *truths = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import covered, read_paf
hap = lambda c: "#".join(c.split("#")[:2])
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p))
haps = {f[0]: "cer42" if f[1] == "Saccharomyces cerevisiae" else "other5" for f in rd(species) if "#" in f[0] and f[0] != "S288C#0"}
assert Counter(haps.values()) == {"cer42": 42, "other5": 5}, haps
reg = [(f[0], f[2], f[3], f[4], int(f[5]), int(f[6])) for f in rd(f"{S}/regions/regions.tsv") if f[0] != "name"]
best = {(f[0], f[1]): f[2] == "1" and (f[3], int(f[4]), int(f[5])) for f in rd(f"{S}/regions/truth.tsv") if f[1] in haps}


def places(recs, s, e):
    f, g, v = min(e - s, 1000), defaultdict(list), []
    for r in recs:
        if r.qs < e and s < r.qe: g[r.tn, r.strand].append(r)
    for (t, st), rs in g.items():
        if min(covered([x for r in rs for x in r.aligned(a, a + f)], a, a + f) / f for a in (s, e - f)) < 0.9: continue
        first, last = min((r for r in rs if r.qs < s + f), key=lambda r: r.qs), max((r for r in rs if e - f < r.qe), key=lambda r: r.qe)
        a, b = first.lift(max(s, first.qs)), last.lift(min(e, last.qe))
        if (a <= b if st == "+" else b <= a) and abs(b - a) - (e - s) <= 100000: v.append((t, min(a, b), max(a, b)))
    return v


def intervals(p):
    d = defaultdict(list)
    for f in rd(p): d[f[3], hap(f[0])].append((f[0], int(f[1]), int(f[2])))
    return d


RUNS = {os.path.basename(p)[:-5]: (intervals(f"{p[:-5]}/r0.sup"), intervals(f"{p[:-5]}/q.bed")) for p in sorted(glob.glob(f"{W}/runs/*.done"))}
KEYS = ("homologs", "found", "elsewhere", "nothing", "part", "other", "gained", "lost")
with open(out, "w") as o, open(f"{W}/homologs.tsv", "w") as w20:
    w20.write("region\thaplotype\thaplotypes\thalf\tstratum\tplaces\t" + "\t".join(RUNS) + "\n")
    o.write("truth\tsetting\thaplotypes\thalf\tstratum\t" + "\t".join(KEYS) + "\n")
    for name, d in (t.split("=") for t in truths):
        n = defaultdict(Counter)
        for h, group in haps.items():
            recs = read_paf(f"{d}/{h}.paf", primary_only=name != "wfmash")
            for x, stratum, half, c, s, e in reg:
                P = places(recs.get(c, []), s, e); on = lambda v: any(t == q and a < z and y < b for t, a, b in P for q, y, z in v)
                if d == f"{S}/truth": assert best[x, h] in P if best[x, h] else not P, (x, h, best[x, h], P)
                if not P: continue
                k = {}
                for r, (sup, q) in RUNS.items():
                    v, w = sup.get((x, h), []), q.get((x, h), [])
                    k[r] = "found" if on(v) else "elsewhere" if v else "nothing" if not w else "part" if on(w) else "other"
                for r in RUNS:
                    a, b = k[r] == "found", k[f"paf.{r.split('.')[-1]}"] == "found"
                    for z in ("all", stratum): n[r, group, half, z] += Counter(["homologs", k[r]] + ["gained"] * (a > b) + ["lost"] * (a < b))
                if d == f"{S}/truth": w20.write("\t".join((x, h, group, half, stratum, ",".join(f"{t}:{a}-{b}" for t, a, b in P), *k.values())) + "\n")
        for k, c in sorted(n.items()): o.write("\t".join((name, *k, *(str(c[y]) for y in KEYS))) + "\n")
print("done", file=sys.stderr)
