# Locityper 1.8.2, every magnet of every test (perm.py): did a right pair reach the last stage of Locityper (list "options" of res.json.gz), and by how much did it lose? Control: the right people of the same regions and the distance of their best wrong pair
# locmag.py JOBS -> locmag.hap.tsv (one row per wrong haplotype on a magnet), locmag.tsv (sums per test)
import sys, os, collections, gzip, json, pickle, time, statistics as st
from concurrent.futures import ProcessPoolExecutor
from s2 import *
MP = "/moosefs/guarracino/impg-paper/"; CI = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/locityper/"; V = "/gt.1.8.2--hd612981_0"
LOC = {"cmrg-hprc": MP + "genotype-human-locityper/cmrg-hprc", "sv-hgsvc": MP + "genotype-human-locityper/sv-hgsvc", "cmrg-hgsvc": CI + "cmrg-hgsvc", "sv-hprc": CI + "sv-hprc", "cmrg-new": MP + "genotype-human-new/cmrg-new", "sv-new": MP + "genotype-human-new/sv-new"}
WR = pickle.load(open(D0 + "why-magnets/wrong.pkl", "rb"))
def one(t, r, q, y, fx, ids, o):   # options with right or wrong, the best first
    f = f"{LOC[t]}{V}/{q}/loci/{r}/res.json.gz"; x = json.load(gzip.open(f)); tr = (base(y[3]), base(y[4])); tg = sum(bool(o[a][0].any()) for a in tr) if t.endswith("new") else 2; g = lambda n, a: bool(o[a][0][fx[n]]); O = []
    for k in x["options"]:
        a, b = k["genotype"].split(","); O.append((max(g(a, tr[0]) + g(b, tr[1]), g(a, tr[1]) + g(b, tr[0])) >= tg, k["lik_mean"], k["lik_sd"], {ids[fx[a]], ids[fx[b]]}, k["genotype"]))
    top = next(k for k in O if k[4] == x["genotype"]); return x, O, top
def job(a):
    t, r = a; rows, best = allrows(); names, ln, ids, o = good(PANEL.get(t, t))[r]; fx = {n: i for i, n in enumerate(names)}; g = collections.defaultdict(list); H = []; C = []
    for s, i, tr in WR.get((t, "Locityper", r), []): g[ids[i] if isinstance(i, int) else i].append((s, i, tr))
    M = {k: v for k, v in g.items() if len({x[0] for x in v}) >= 3 or os.environ.get("ALLWRONG")}
    if not M: return H, C
    bad = {s for v in g.values() for s, _, _ in v}; memo = {}
    for k, L in M.items():
        for q, i, tr in L:
            if q not in memo: memo[q] = one(t, r, q, rows[t]["Locityper"][q, r], fx, ids, o)
            x, O, top = memo[q]; R = [z for z in O if z[0]]; b = max(R, key=lambda z: z[1]) if R else None; other = [z for z in O if z[3] != top[3]]
            H.append((t, r, k, q, len(O), int(bool(R)), f"{top[1] - b[1]:.2f}" if b else "", f"{(top[1] - b[1]) / max(1e-9, (top[2] ** 2 + b[2] ** 2) ** .5):.2f}" if b else "", f"{x['quality']:.1f}", x["total_reads"], x["unexpl_reads"], f"{x['weight_dist']:.3f}", int(top[0])))
    for (q, x), y in rows[t]["Locityper"].items():
        if x == r and y[7] == "ok" and q not in bad:
            x_, O, top = one(t, r, q, y, fx, ids, o); W = [z for z in O if not z[0]]; b = max(W, key=lambda z: z[1]) if W else None; C.append((t, r, q, len(O), int(top[0]), f"{top[1] - b[1]:.2f}" if b else "", f"{x_['quality']:.1f}", x_["total_reads"], x_["unexpl_reads"], f"{x_['weight_dist']:.3f}"))
    return H, C
if __name__ == "__main__":
    t0 = time.time(); OUT = os.environ.get("OUT", "locmag"); A = [(t, r) for t, p, r in WR if p == "Locityper" and (len(sys.argv) < 3 or r in sys.argv[2:])]; HH = []; CC = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for H, C in ex.map(job, A, chunksize=4): HH += H; CC += C
    f = open(OUT + ".hap.tsv", "w"); print("test", "region", "magnet", "person", "options", "right_pair_among_them", "lik_called_minus_lik_right", "in_sd", "quality", "reads", "unexplained", "weight_dist", "called_is_right", sep="\t", file=f); [print(*y, sep="\t", file=f) for y in HH]
    f = open(OUT + ".tsv", "w"); hd = ("test", "wrong_haplotypes_on_magnets", "people_x_regions", "right_pair_in_the_last_stage", "of_these_within_1_sd", "median_log10_likelihood_lost", "median_quality_wrong", "right_people_x_regions_of_the_same_regions", "right_with_a_wrong_pair_in_the_last_stage", "median_log10_likelihood_won", "median_quality_right"); print(*hd, sep="\t", file=f); print(*hd, sep="\t"); q = lambda v: f"{st.median(v):.1f}" if v else "none"
    for t in (*SIX, "all"):
        h = [y for y in HH if t in (y[0], "all")]; u = {(y[0], y[1], y[3]): y for y in h}; c = [y for y in CC if t in (y[0], "all")]; k = [y for y in u.values() if y[5]]; w = [y for y in c if y[5] != ""]
        z = (t, len(h), len(u), len(k), sum(float(y[7]) <= 1 for y in k), q([float(y[6]) for y in k]), q([float(y[8]) for y in u.values()]), len(c), len(w), q([float(y[5]) for y in w]), q([float(y[6]) for y in c])); print(*z, sep="\t", file=f); print(*z, sep="\t")
    print("called pair counted as right here (assignment differs from the score table)", sum(y[12] for y in HH), "done", round(time.time() - t0), "s")
