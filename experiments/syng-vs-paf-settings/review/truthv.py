"""Truth variants: the experiment's 03-truth.py rule with one choice changed at a time. Reuses its svp.py (PAF liftover).
Per variant writes name, haplotype, spans, span_minus_len. Variants: flank F (bp), flank coverage COV, insertion cap GAP
(none = no cap), NOINV (1: a spanning pair turns non-spanning when the span contig has an opposite-strand record with
>= 500 bp of the window aligned inside the homolog span), PRIMARY (1: tp:A:P records only; wfmash writes no tp tag).
Usage: python3 -I truthv.py SVP_DIR WINDOWS_TSV PAF_DIR OUT_TSV F COV GAP NOINV PRIMARY
"""
import sys, os, glob
sys.path.insert(0, sys.argv[1])
from svp import log, read_paf, covered

win_tsv, pdir, out, F, COV, GAP, NOINV, PRIM = sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), float(sys.argv[6]), \
    None if sys.argv[7] == "none" else int(sys.argv[7]), sys.argv[8] == "1", sys.argv[9] == "1"
log(f"start truthv: windows {win_tsv}, alignments {pdir}, flank {F}, cov {COV}, gap {GAP}, noinv {NOINV}, primary {PRIM}")
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(win_tsv)]
ix = {k: hdr.index(k) for k in ("name", "chrom", "start", "end")}
wins = [(r[ix["name"]], r[ix["chrom"]], int(r[ix["start"]]), int(r[ix["end"]])) for r in rows]
haps = sorted(os.path.basename(p)[:-4] for p in glob.glob(f"{pdir}/*.paf"))
assert len(haps) == 47, haps


def best_span(recs, s, e):
    f = min(e - s, F)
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
            continue
        cand = (tn, st, min(tl, tr), max(tl, tr), cl, cr)
        if best is None or min(cl, cr) > min(best[4], best[5]):
            best = cand
    return best


n_span = n_inv = 0
with open(out, "w") as fh:
    fh.write("name\thaplotype\tspans\tspan_minus_len\n")
    for h in haps:
        by_q = read_paf(f"{pdir}/{h}.paf", primary_only=PRIM)
        for name, c, s, e in wins:
            recs = by_q.get(c, [])
            b = best_span(recs, s, e)
            sp = b is not None and min(b[4], b[5]) >= COV and (GAP is None or b[3] - b[2] - (e - s) <= GAP)
            if sp and NOINV:
                for r in recs:
                    if r.tn == b[0] and r.strand != b[1] and r.qs < e and s < r.qe:
                        lo, hi = r.lift_range(s, e)
                        if covered(r.aligned(s, e), s, e) >= 500 and lo < b[3] and b[2] < hi:
                            sp = False; n_inv += 1
                            break
            n_span += sp
            fh.write(f"{name}\t{h}\t{int(sp)}\t{b[3] - b[2] - (e - s) if b else 'NA'}\n")
        log(f"haplotype {h}: cumulative spanning {n_span}")
log(f"end truthv: {len(wins) * len(haps)} pairs, {n_span} spanning, {n_inv} turned non-spanning by an inversion")
