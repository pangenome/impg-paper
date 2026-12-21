"""Score every finished setting against the PAF truth (02-run.sh paf: impg on COSIGT's minimap2 PAF, same -d 10k), per stratum and multi-copy region.
Spanning: haplotype in the refine --max-extension 0 support output (precision, recall vs the PAF support). bp: query intervals vs
PAF intervals per region and haplotype; offtarget_bp = output bp outside the PAF intervals, far_bp = output bp more than 1 Mb outside
the span of the pair's PAF intervals on that contig, or on a contig without one. Each index holds one chromosome, so there is no off-chromosome bp.
Copies (AMY1A, SMN1, RHD, CYP2D6, LPA_KIV2): minimap2 hits of the region on a haplotype (04-copies.sh) with identity >= 0.9 and region coverage
>= 0.5, overlapping hits merged = truth copies; a copy is found when output intervals cover >= 50% of it.
GRCh38 (the query) is not scored. Usage: python3 -I 05-eval.py W OUTDIR SETTING...
"""
import sys, glob, gzip
from collections import defaultdict

W, out, settings = sys.argv[1], sys.argv[2], sys.argv[3:]
log = lambda m: print(m, file=sys.stderr, flush=True)
hap_of = lambda c: "#".join(c.split("#")[:2])
REF = "grch38#1"
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{W}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
haps = sorted({hap_of(l.split("\t")[1]) for f in glob.glob(f"{W}/../genotype-human/fair/syng/chr*/panel.syng.names") for l in open(f)} - {REF})
assert len(haps) == 77, len(haps)
log(f"start eval: {len(reg)} regions, {len(haps)} haplotypes, settings {settings}")


def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]:
            o[-1][1] = max(o[-1][1], b)
        else:
            o.append([a, b])
    return o


ovl = lambda u, w: sum(max(0, min(b, d) - max(a, c)) for a, b in u for c, d in w)


def read_run(s):
    assert open(f"{W}/runs/{s}.done").read().strip() == "0", s
    iv = defaultdict(lambda: defaultdict(list))
    for l in open(f"{W}/runs/{s}/q.bed"):
        c, a, b, n = l.split("\t")[:4]
        if hap_of(c) != REF:
            iv[(n, hap_of(c))][c].append((int(a), int(b)))
    sup = defaultdict(set)
    for l in open(f"{W}/runs/{s}/r0.sup"):
        c, a, b, n = l.rstrip("\n").split("\t")[:4]
        sup[n].add(hap_of(c))
    t = [l.rstrip("\n").split("\t") for l in open(f"{W}/runs/{s}/time.tsv")]
    tm = (sum(float(x[2]) for x in t), sum(float(x[3]) for x in t), max(int(x[4]) for x in t))
    return {k: {c: union(v) for c, v in d.items()} for k, d in iv.items()}, sup, tm


# truth copies
COPY = {n for n in reg if n.split("_mc_")[-1] in ("AMY1A", "SMN1", "RHD", "CYP2D6", "LPA_KIV2")}
cop = defaultdict(lambda: defaultdict(list))
by_tgt = {(r["chrom"], int(r["start"]) + 1, int(r["end"])): n for n, r in reg.items() if r["stratum"] == "multicopy"}
for f in glob.glob(f"{W}/copies/chr*.paf"):
    for l in open(f):
        x = l.split("\t")
        c, ab = x[5].split("#")[2].split(":")
        n = by_tgt[(c, *map(int, ab.split("-")))]
        if int(x[9]) / int(x[10]) >= 0.9 and (int(x[8]) - int(x[7])) / int(x[6]) >= 0.5:
            cop[(n, hap_of(x[0]))][x[0]].append((int(x[2]), int(x[3])))
cop = {k: {c: union(v) for c, v in d.items()} for k, d in cop.items()}
log(f"truth copies: {sum(len(v) for d in cop.values() for v in d.values())} in {len(cop)} region-haplotype pairs")

T_iv, T_sup, _ = read_run("paf")
CNT = ("pairs", "truth_span", "call_span", "tp", "fp", "fn", "truth_bp", "out_bp", "overlap_bp", "offtarget_bp", "far_bp")
mt = open(f"{out}/metrics.tsv", "w")
mt.write("setting\tstratum\tregions\t" + "\t".join(CNT) + "\tprecision\trecall\tbp_recall\tbp_precision\twall_s\tuser_s\tmax_rss_kib\n")
ct = open(f"{out}/copies.tsv", "w")
ct.write("setting\tregion\thaplotypes_with_copies\ttruth_copies\tfound_copies\thaps_all_found\thaps_fewer\tmean_truth\tmean_found\n")
ch = gzip.open(f"{out}/copies.hap.tsv.gz", "wt")
ch.write("setting\tregion\thaplotype\ttruth_copies\tfound_copies\n")
rg = gzip.open(f"{out}/regions.tsv.gz", "wt")
rg.write("setting\tregion\tstratum\t" + "\t".join(CNT) + "\n")
for s in settings:
    iv, sup, tm = read_run(s)
    acc = defaultdict(lambda: defaultdict(int))
    nreg = defaultdict(int)
    for n, r in reg.items():
        for g in ("all", r["stratum"]) + ((n,) if r["stratum"] == "multicopy" else ()):
            nreg[g] += 1
        for h in haps:
            ts, cs = h in T_sup.get(n, ()), h in sup.get(n, ())
            tiv, oiv = T_iv.get((n, h), {}), iv.get((n, h), {})
            c = {"pairs": 1, "truth_span": ts, "call_span": cs, "tp": ts and cs, "fp": cs and not ts, "fn": ts and not cs,
                 "truth_bp": sum(b - a for v in tiv.values() for a, b in v), "out_bp": sum(b - a for v in oiv.values() for a, b in v),
                 "overlap_bp": sum(ovl(v, tiv[k]) for k, v in oiv.items() if k in tiv),
                 "far_bp": sum(ovl(v, [(0, a - 10**6) for a, b in tiv[k][:1]] + [(b + 10**6, 10**12) for a, b in tiv[k][-1:]]) if k in tiv
                               else sum(b - a for a, b in v) for k, v in oiv.items())}
            c["offtarget_bp"] = c["out_bp"] - c["overlap_bp"]
            for g in ("all", r["stratum"], "r:" + n) + ((n,) if r["stratum"] == "multicopy" else ()):
                for k, v in c.items():
                    acc[g][k] += int(v)
            if n in COPY:
                tc = cop.get((n, h), {})
                nt = sum(len(v) for v in tc.values())
                nf = sum(ovl([(a, b)], oiv.get(k, [])) >= 0.5 * (b - a) for k, v in tc.items() for a, b in v)
                acc[n]["t"] += nt; acc[n]["f"] += nf; acc[n]["h"] += nt > 0
                acc[n]["all"] += nt > 0 and nf == nt; acc[n]["fewer"] += nf < nt
                ch.write(f"{s}\t{n}\t{h}\t{nt}\t{nf}\n")
    for g in ("all", "cmrg_nonsd", "cmrg_sd", "multicopy") + tuple(n for n, r in reg.items() if r["stratum"] == "multicopy"):
        a = acc[g]
        f = lambda x, y: f"{x / y:.4f}" if y else "nan"
        mt.write(f"{s}\t{g}\t{nreg[g]}\t" + "\t".join(str(a[k]) for k in CNT) + f"\t{f(a['tp'], a['call_span'])}\t{f(a['tp'], a['truth_span'])}"
                 f"\t{f(a['overlap_bp'], a['truth_bp'])}\t{f(a['overlap_bp'], a['out_bp'])}\t{tm[0]:.1f}\t{tm[1]:.1f}\t{tm[2]}\n")
    for n, r in reg.items():
        rg.write(f"{s}\t{n}\t{r['stratum']}\t" + "\t".join(str(acc["r:" + n][k]) for k in CNT) + "\n")
        if n in COPY:
            a = acc[n]
            ct.write(f"{s}\t{n}\t{a['h']}\t{a['t']}\t{a['f']}\t{a['all']}\t{a['fewer']}\t{a['t'] / max(a['h'], 1):.2f}\t{a['f'] / max(a['h'], 1):.2f}\n")
    log(f"{s}: all tp {acc['all']['tp']} fp {acc['all']['fp']} fn {acc['all']['fn']}, offtarget_bp {acc['all']['offtarget_bp']}")
for f in (mt, ct, ch, rg):
    f.close()
log("end eval")
