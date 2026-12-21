"""Truth, independent of impg: per window and haplotype, from minimap2 -x asm20 -c primary records of the S288C#0 chromosomes
(query) onto the haplotype (target).
A haplotype spans the window [s, e) (L = e - s, flank f = min(L, 1000), the span_bp of impg refine) when the primary records
of one target contig and strand align (M, =, X bases) >= COV of the left flank [s, s + f) and of the right flank [e - f, e), the lifted left
and right ends are in colinear order, and the homolog span is at most L + GAP bp (homolog insertions up to GAP bp; deletions
of any size). Main: COV 0.9, GAP 100 kb; the label is also written at COV 0.5 and 1.0 and at GAP 20 kb, 50 kb and none.
Truth intervals (bp metrics): the lifted primary records clipped to the window, plus the homolog span when the haplotype spans.
Usage: python3 -I 03-truth.py WINDOWS_TSV TRUTH_DIR OUT_TSV   (WINDOWS_TSV columns name, chrom, start, end, with a header)
"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, read_paf, covered, union

win_tsv, tdir, out = sys.argv[1:4]
COVS, GAPS, COV, GAP = (0.5, 0.9, 1.0), (20000, 50000, 100000, None), 0.9, 100000
log(f"start truth: windows {win_tsv}, truth alignments {tdir}, main cov {COV} gap {GAP}")
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(win_tsv)]
ix = {k: hdr.index(k) for k in ("name", "chrom", "start", "end")}
wins = [(r[ix["name"]], r[ix["chrom"]], int(r[ix["start"]]), int(r[ix["end"]])) for r in rows]
haps = sorted(os.path.basename(p)[:-4] for p in glob.glob(f"{tdir}/*.paf"))
assert len(haps) == 47, haps
log(f"{len(wins)} windows, {len(haps)} haplotypes")


def best_span(recs, s, e):
    """(contig, strand, lo, hi, cov_left, cov_right) of the group with the most flank coverage, or None."""
    f = min(e - s, 1000)
    groups = {}
    for r in recs:
        if r.qs < e and s < r.qe:
            groups.setdefault((r.tn, r.strand), []).append(r)
    best = None
    for (tn, st), g in groups.items():
        cl = covered([x for r in g for x in r.aligned(s, s + f)], s, s + f) / f
        cr = covered([x for r in g for x in r.aligned(e - f, e)], e - f, e) / f
        if cl == 0 or cr == 0:
            continue
        rl = min((r for r in g if r.qs < s + f and s < r.qe), key=lambda r: r.qs)
        rr = max((r for r in g if r.qs < e and e - f < r.qe), key=lambda r: r.qe)
        tl, tr = rl.lift(max(s, rl.qs)), rr.lift(min(e, rr.qe))
        if (st == "+" and tl > tr) or (st == "-" and tl < tr):
            continue  # flanks out of colinear order
        cand = (tn, st, min(tl, tr), max(tl, tr), cl, cr)
        if best is None or min(cl, cr) > min(best[4], best[5]):
            best = cand
    return best


n_span = 0
with open(out, "w") as fh:
    fh.write("name\thaplotype\tspans\tcontig\tspan_start\tspan_end\tspan_minus_len\tcov_left\tcov_right\t"
             + "\t".join(f"spans_cov{c}" for c in COVS) + "\t" + "\t".join(f"spans_gap{g or 'none'}" for g in GAPS)
             + "\ttruth_bp\ttruth_intervals\n")
    for h in haps:
        by_q = read_paf(f"{tdir}/{h}.paf")
        for name, c, s, e in wins:
            recs = by_q.get(c, [])
            b = best_span(recs, s, e)
            iv = {}
            for r in recs:
                x = r.lift_range(s, e)
                if x:
                    iv.setdefault(r.tn, []).append(x)
            ok = lambda cov, gap: b is not None and min(b[4], b[5]) >= cov and (gap is None or b[3] - b[2] - (e - s) <= gap)
            sp = ok(COV, GAP)
            if sp:
                iv.setdefault(b[0], []).append((b[2], b[3]))
            ivs = {k: union(v) for k, v in iv.items()}
            tbp = sum(y - x for v in ivs.values() for x, y in v)
            n_span += sp
            fh.write(f"{name}\t{h}\t{int(sp)}\t" + ("\t".join(map(str, (b[0], b[2], b[3], b[3] - b[2] - (e - s), f"{b[4]:.3f}", f"{b[5]:.3f}"))) if b else "-\t-\t-\t-\t0\t0")
                     + "\t" + "\t".join(str(int(ok(cv, GAP))) for cv in COVS) + "\t" + "\t".join(str(int(ok(COV, g))) for g in GAPS)
                     + f"\t{tbp}\t" + (",".join(f"{k}:{x}-{y}" for k, v in sorted(ivs.items()) for x, y in v) or "-") + "\n")
        log(f"haplotype {h}: done, cumulative spanning pairs {n_span}")
log(f"end truth: {len(wins) * len(haps)} window-haplotype pairs, {n_span} spanning")
