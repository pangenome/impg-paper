# Part 1. Magnets: wrong haplotypes on a panel sequence that is called wrongly in at least 3 people of the region, against wrong calls that fall at random on the panel sequences that would be wrong for that haplotype (region totals and people kept). Equal sequences count as one.
# perm.py PERMUTATIONS JOBS -> perm.tsv (test, program), magnets.tsv (one row per magnet), wrong.pkl
import sys, collections, pickle, time, statistics as st
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from load import *
GP = {p: pickle.load(open(f"good.{p}.pkl", "rb")) for p in ("cmrg-hprc", "cmrg-hgsvc", "sv-hprc", "sv-hgsvc")}
TT = pickle.load(open("thash.pkl", "rb")); CO = {"cmrg-new": "cmrg-hprc", "sv-new": "sv-hgsvc"}
base = lambda n: n.split("(")[0]
def pairs(t, y):   # the two calls -> [(panel index or the name of a sequence that is only in the SYNG index, true name, right, countable)]. Assignment to the true haplotypes with more right calls, the first two in order when equal. Sequences outside the panel file: right or wrong from the score table
    names, ln, ids, o = GP[PANEL.get(t, t)][y[-1]]; ix = IX.setdefault((PANEL.get(t, t), y[-1]), {n: i for i, n in enumerate(names)}); p = [ix.get(base(y[1]), base(y[1])), ix.get(base(y[2]), base(y[2]))]; tr = [base(y[3]), base(y[4])]
    r = [[bool(o[tr[j]][0][p[i]]) if isinstance(p[i], int) else y[5 + i] > 33 for j in (0, 1)] for i in (0, 1)]
    q = [(0, 1), (1, 0)] if r[0][1] + r[1][0] > r[0][0] + r[1][1] else [(0, 0), (1, 1)]
    return [(p[i], tr[j], r[i][j], bool(o[tr[j]][0].any()) if t in best else True) for i, j in q]
IX = {}
def job(a):
    t, p, r, L, nperm, seed = a; TH = {**TT[CO.get(t, t), r], **TT[PANEL.get(t, t), r]}; names, ln, ids, o = GP[PANEL.get(t, t)][r]; extra = sorted({i for _, i, _ in L if isinstance(i, str)}); nx = max(ids) + 1; L = [(s, i if isinstance(i, int) else len(names) + extra.index(i), tr) for s, i, tr in L]; ids = np.array(list(ids) + [nx + j for j in range(len(extra))]); g = np.random.default_rng(seed); obs = collections.defaultdict(set); hap = collections.Counter()
    for s, i, tr in L: obs[ids[i]].add(s); hap[ids[i]] += 1
    mag = {k for k, v in obs.items() if len(v) >= 3}; O = sum(hap[k] for k in mag); E = np.zeros(nperm); U = np.zeros(nperm); EM = np.zeros(nperm)
    pool = [np.flatnonzero(~o[tr][0]) for _, _, tr in L]; ppl = {s: k for k, s in enumerate(sorted({s for s, _, _ in L}))}; pi = np.array([ppl[s] for s, _, _ in L])
    if len(ppl) >= 3:
        for w, res in ((0, E), (1, U)):
            D = np.stack([ids[(pool[k] if w == 0 else np.arange(len(names)))[g.integers(0, len(pool[k]) if w == 0 else len(names), nperm)]] for k in range(len(L))], 1)
            for x in range(nperm):
                d = D[x]; u, c = np.unique(d, return_counts=True)
                if c.max() < 3: continue
                for k in u[c >= 3]:
                    m = d == k
                    if len(set(pi[m])) >= 3: res[x] += m.sum(); EM[x] += w == 0
    nm_ = list(names) + extra; return t, p, r, len(L), O, len(mag), E, U, EM, [(nm_[int(np.flatnonzero(ids == k)[0])], int((ids[:len(names)] == k).sum()), len(obs[k]), hap[k], len({TH[tr] for s, i, tr in L if ids[i] == k})) for k in mag]
if __name__ == "__main__":
    nperm, nj = int(sys.argv[1]), int(sys.argv[2]); t0 = time.time(); rows, best = load(); J = []; W = collections.defaultdict(list); chk = collections.Counter()
    for t in SIX:
        for p in PROG:
            for (s, r), y in rows[t][p].items():
                if y[7] != "ok": continue
                z = pairs(t, y + (r,)); chk[t, p, "calls outside the panel file"] += sum(isinstance(x[0], str) for x in z)
                chk[t, p, "haplotypes"] += 2; chk[t, p, "right here"] += sum(x[2] for x in z); chk[t, p, "right in the score table"] += (y[5] > 33) + (y[6] > 33); chk[t, p, "sample-regions with another count"] += sum(x[2] for x in z) != (y[5] > 33) + (y[6] > 33)
                for i, tr, ok, can in z:
                    if not ok and can: W[t, p, r].append((s, i, tr))
    for t in SIX:
        for p in PROG: print(t, p, {k[2]: v for k, v in chk.items() if k[:2] == (t, p)}, "wrong haplotypes counted", sum(len(v) for k, v in W.items() if k[:2] == (t, p)), flush=True)
    pickle.dump(dict(W), open("wrong.pkl", "wb")); T = {}; mo = open("magnets.tsv", "w"); print("test", "program", "region", "gene", "panel_sequence", "same_sequence_names", "length", "people_wrong", "haplotypes_wrong", "distinct_true_haplotypes", "people_in_region", "haplotypes_wrong_in_region", sep="\t", file=mo); gene = {r: y[0] for t in SIX for (s, r), y in rows[t]["SYNG"].items()}; npeo = collections.Counter((t, p, r) for t in SIX for p in PROG for (s, r), y in rows[t][p].items() if y[7] == "ok")
    with ProcessPoolExecutor(nj) as x:
        for t, p, r, n, O, m, E, U, EM, L in x.map(job, [(*k, v, nperm, i) for i, (k, v) in enumerate(sorted(W.items()))], chunksize=8):
            a = T.setdefault((t, p), [0, 0, 0, np.zeros(nperm), np.zeros(nperm), 0, np.zeros(nperm)]); a[0] += n; a[1] += O; a[2] += m; a[3] += E; a[4] += U; a[5] += m > 0; a[6] += EM
            for k, nn, np_, h, d in sorted(L, key=lambda z: -z[2]):
                names, ln, ids, o = GP[PANEL.get(t, t)][r]; a_, b_ = k.rsplit(":", 1)[1].split("-"); print(t, p, r, gene.get(r, ""), k, nn, ln[names.index(k)] if nn else int(b_) - int(a_), np_, h, d, npeo[t, p, r], n, sep="\t", file=mo)
    f = open("perm.tsv", "w"); H = ("test", "program", "people", "wrong_haplotypes", "on_magnets", "percent", "magnets", "regions_with_a_magnet", "expected_at_random", "sd", "max_of_permutations", "expected_percent", "fold", "p", "expected_magnets", "expected_uniform_on_all_names"); print(*H, sep="\t", file=f); print(*H, sep="\t")
    for t in SIX:
        for p in PROG:
            n, O, m, E, U, R, EM = T[t, p]; v = (t, p, len({s for s, _ in rows[t][p]}), n, O, f"{100 * O / n:.1f}", m, R, f"{E.mean():.1f}", f"{E.std():.1f}", int(E.max()), f"{100 * E.mean() / n:.1f}", f"{O / max(E.mean(), 1e-9):.1f}", f"{(1 + (E >= O).sum()) / (nperm + 1):.4f}", f"{EM.mean():.1f}", f"{U.mean():.1f}"); print(*v, sep="\t", file=f); print(*v, sep="\t")
    print("done", round(time.time() - t0), "s")
