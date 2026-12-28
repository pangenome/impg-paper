# USP14 (SV regions), the pile-up of the graph programs: where on GRCh38 are the reads of the region aligned, with which mapping quality, and where are their mates? Every person of the three SV tests, reads of the region from the CRAM of the 1000 Genomes, windows of 1 kb
# pile-up = windows with over 5 times the median reads of the person's windows. Control: the other windows of the same person. usp14.py JOBS -> usp14.tsv (one row per window, medians of the people), printed sums
import sys, collections, subprocess, statistics as st
from concurrent.futures import ProcessPoolExecutor
from origin import cram
from load import load
R = "chr18_68526_280967"; c, a, b = R.split("_"); a, b = int(a), int(b)
def one(q):
    f = cram(q)
    if not f: return q, None
    W = collections.defaultdict(lambda: [0, 0, 0]); M = collections.defaultdict(collections.Counter)
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", "--input-fmt-option", "required_fields=0x1ff", f, f"{c}:{a}-{b}"], stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        y = l.split("\t", 9); x = int(y[3]); w = x // 1000; W[w][0] += 1; W[w][1] += int(y[4]) == 0
        if not int(y[1]) & 8 and not (y[6] in ("=", c) and abs(int(y[7]) - x) < 2000): W[w][2] += 1; M[w][c if y[6] == "=" else y[6], int(y[7]) // 1000000] += 1
    assert p.wait() == 0
    return q, ({k: tuple(v) for k, v in W.items()}, {k: dict(v) for k, v in M.items()})
if __name__ == "__main__":
    rows, best = load(); P = {t: sorted({s for s, r in rows[t]["FastGA"] if r == R}) for t in ("sv-hgsvc", "sv-hprc", "sv-new")}; A = sorted({q for v in P.values() for q in v})
    with ProcessPoolExecutor(int(sys.argv[1])) as x: D = dict(x.map(one, A))
    print("people", {t: len(v) for t, v in P.items()}, "different people", len(A), "with a CRAM", sum(v is not None for v in D.values())); D = {q: v for q, v in D.items() if v}
    n = {q: st.median(v[0].get(w, (0,))[0] for w in range(a // 1000, b // 1000 + 1)) for q, v in D.items()}; F = open("usp14.tsv", "w"); print("window_kb", "people", "median_reads", "median_reads_over_the_median_window", "share_mapping_quality_0", "share_mate_elsewhere", sep="\t", file=F)
    for w in range(a // 1000, b // 1000 + 1): L = [(v[0].get(w, (0, 0, 0)), n[q]) for q, v in D.items()]; T = sum(y[0] for y, _ in L); print(w, len(L), st.median(y[0] for y, _ in L), f"{st.median(y[0] / k for y, k in L):.2f}", *(f"{sum(y[i] for y, _ in L) / T:.3f}" if T else "none" for i in (1, 2)), sep="\t", file=F)
    for t, Q in P.items():
        Q = [q for q in Q if q in D]; o = {True: [], False: []}; pl = collections.Counter(); nw = []
        for q in Q:
            W, M = D[q]; hi = {w for w, y in W.items() if y[0] > 5 * n[q]}; m = collections.Counter()
            for k in (True, False): S = [y for w, y in W.items() if (w in hi) == k]; T = sum(y[0] for y in S); o[k].append((T, len(S), sum(y[1] for y in S) / T if T else None, sum(y[2] for y in S) / T if T else None))
            [m.update(M[w]) for w in hi if w in M]; pl.update(m); nw.append(len(m))
        f = lambda k, i: st.median(y[i] for y in o[k] if y[i] is not None); print(t, "people with a CRAM", len(Q), *(f"| {'pile-up' if k else 'other windows'}: median windows {f(k, 1)} reads {f(k, 0)} mapping quality 0 {f(k, 2):.3f} mate elsewhere {f(k, 3):.3f}" for k in (True, False)), "| mates of the pile-up: different 1 Mb windows, median", st.median(nw), "first places", "; ".join(f"{a_}:{b_}-{b_ + 1} Mb {n_ / sum(pl.values()):.3f}" for (a_, b_), n_ in pl.most_common(6)))
