"""Where impg misses a homolog and where the returned bases outside the homolog lie, per input and stratum (all regions of both halves, 42 other S. cerevisiae haplotypes).
Missed (the haplotype spans the region in the minimap2 truth, impg refine does not list it), from the intervals of impg query: nothing (no interval in that haplotype), elsewhere
(intervals, none on the homolog), part (an interval on the homolog that does not reach both ends). Outside: on another chromosome than the region, or on the same.
missed_nothing_in_paf: those of missed_nothing for which the PAF has no record between the region and that haplotype either (only for a SETTING with its PAF).
Usage: python3 -I 05-weak.py S W SPECIES_TSV OUT_TSV SETTING[=PAF]...   (S = syng-vs-paf-settings: regions, truth, svp.py)"""
import sys
from collections import Counter, defaultdict
S, W, species, out, *runs = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import chrom_label, overlap_bp, union
hap = lambda c: "#".join(c.split("#")[:2])
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p))
cer = {f[0] for f in rd(species) if f[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
assert len(cer) == 42, len(cer)
reg = {f[0]: f for f in rd(f"{S}/regions/regions.tsv")}
true = {(f[0], f[1]): f for f in rd(f"{S}/regions/truth.tsv") if f[1] in cer}
KEYS = ("missed_nothing", "missed_nothing_in_paf", "missed_elsewhere", "missed_part", "outside_other_chromosome", "outside_same_chromosome")
with open(out, "w") as o:
    o.write("setting\thalf\tstratum\thomologs\t" + "\t".join(KEYS) + "\n")
    for r, _, paf in (x.partition("=") for x in runs):
        aln = defaultdict(list)   # S288C contig and haplotype -> intervals of the records on S288C, both directions
        for l in open(paf) if paf else ():
            f = l.split("\t", 9)
            for a, s, e, b in ((f[0], f[2], f[3], f[5]), (f[5], f[7], f[8], f[0])):
                if hap(a) == "S288C#0" and hap(b) in cer: aln[a, hap(b)].append((int(s), int(e)))
        iv, n = defaultdict(lambda: defaultdict(list)), defaultdict(Counter)
        for f in rd(f"{W}/runs/{r}/q.bed"):
            if hap(f[0]) in cer: iv[f[3], hap(f[0])][f[0]].append((int(f[1]), int(f[2])))
        sup = {(f[3], hap(f[0])) for f in rd(f"{W}/runs/{r}/r0.sup")}
        for k, t in true.items():
            g = reg[k[0]]; mine = iv.get(k, {}); c = Counter(homologs=t[2] == "1")
            if t[2] == "1" and k not in sup:
                s, e = int(t[4]), int(t[5]); hit = any(a < max(e, s + 1) and s < b for a, b in mine.get(t[3], []))
                c["missed_part" if hit else "missed_elsewhere" if mine else "missed_nothing"] = 1
                if c["missed_nothing"] and paf: c["missed_nothing_in_paf"] = not any(a < int(g[6]) and int(g[5]) < b for a, b in aln[g[4], k[1]])
            tv = defaultdict(list)
            for x in t[-1].split(",") if t[-1] != "-" else []: d, ab = x.rsplit(":", 1); tv[d].append(tuple(map(int, ab.split("-"))))
            for d, v in mine.items(): u = union(v); c["outside_same_chromosome" if chrom_label(d) == chrom_label(g[4]) else "outside_other_chromosome"] += sum(b - a for a, b in u) - overlap_bp(u, union(tv.get(d, [])))
            for z in ("all", g[2]): n[g[3], z] += c
        for (h, z), c in sorted(n.items()): o.write(f"{r}\t{h}\t{z}\t{c['homologs']}\t" + "\t".join("-" if k == "missed_nothing_in_paf" and not paf else str(c[k]) for k in KEYS) + "\n")
