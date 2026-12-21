"""Audit of the pairs behind the -d 40k decision (cer42, refine off).
(a) Every truth-spanning pair with an insertion > 20 kb: truth contig and span, what S288C sequence the minimap2 records
(all, primary and secondary) place inside the inserted part of the haplotype, and the PAF -d 10k / 40k support intervals.
(b) Pairs that -d 40k calls and -d 10k does not: true or false by the truth, and whether the support interval is on the
truth contig and overlaps the truth span.
(c) Over all true calls of -d 10k and -d 40k: support on another contig than the truth homolog, or not overlapping it.
Usage: python3 -I r05-audit.py W SPECIES_TSV OUT_PREFIX
"""
import sys, time
from collections import defaultdict, Counter
W, species, out = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
cer = {l.split("\t")[0] for l in open(species) if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
half = {l.split("\t")[0]: l.split("\t")[3] for l in list(open(f"{W}/regions/regions.tsv"))[1:]}
truth = {}
for l in list(open(f"{W}/regions/truth.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    if f[1] in cer:
        truth[(f[0], f[1])] = (f[2] == "1", f[3], None if f[4] == "-" else int(f[4]), None if f[5] == "-" else int(f[5]), f[6])


def support(d):
    s = defaultdict(list)
    for l in open(f"{W}/runs/paf.d{d}/r0.sup"):
        c, a, b, n = l.rstrip("\n").split("\t")[:4]
        s[(n, "#".join(c.split("#")[:2]))].append((c, int(a), int(b)))
    return s


S = {d: support(d) for d in ("10k", "40k")}
fmt = lambda v: ",".join(f"{c.split('#')[-1]}:{a}-{b}" for c, a, b in v) or "-"
on_truth = lambda k, v: any(c == truth[k][1] and a < truth[k][3] and truth[k][2] < b for c, a, b in v)
# (a)
paf_cache = {}
with open(out + ".ins20k.tsv", "w") as fh:
    fh.write("region\thaplotype\thalf\tspan_minus_len\ttruth_span\tS288C_inside_span_by_minimap2\tpaf_d10k\tpaf_d40k\n")
    for k, (sp, c, a, b, sml) in sorted(truth.items()):
        if not sp or int(sml) < 20001:
            continue
        h = k[1]
        if h not in paf_cache:
            paf_cache[h] = [l.split("\t") for l in open(f"{W}/truth/{h}.paf")]
        inside = Counter()
        for f in paf_cache[h]:
            if f[5] == c and int(f[7]) < b and a < int(f[8]):
                inside[f"{f[0].split('#')[-1]}:{int(f[2]) // 1000}-{int(f[3]) // 1000}kb({f[16] if f[16].startswith('tp') else '?'})"] += 1
        fh.write(f"{k[0]}\t{h}\t{half[k[0]]}\t{sml}\t{c.split('#')[-1]}:{a}-{b}\t{';'.join(sorted(inside))}\t{fmt(S['10k'].get(k, []))}\t{fmt(S['40k'].get(k, []))}\n")
# (b), (c)
cnt = Counter()
with open(out + ".gain40k.tsv", "w") as fh:
    fh.write("region\thaplotype\thalf\ttruth_spans\tspan_minus_len\ttruth_span\tpaf_d40k_support\tsupport_on_truth_span\n")
    for k, (sp, c, a, b, sml) in sorted(truth.items()):
        c10, c40 = k in S["10k"], k in S["40k"]
        for d, called in (("10k", c10), ("40k", c40)):
            if called and sp:
                cnt[(d, "tp")] += 1; cnt[(d, "tp_support_off_truth_span")] += not on_truth(k, S[d][k])
        cnt[("gain", sp)] += c40 and not c10; cnt[("loss", sp)] += c10 and not c40
        if c40 and not c10:
            fh.write(f"{k[0]}\t{k[1]}\t{half[k[0]]}\t{int(sp)}\t{sml}\t{c.split('#')[-1]}:{a}-{b}\t{fmt(S['40k'][k])}\t{int(sp and on_truth(k, S['40k'][k]))}\n")
for k, v in sorted(cnt.items(), key=str):
    log(f"{k}: {v}")
log("end audit")
