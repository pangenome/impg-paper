#!/usr/bin/env python3
"""Test B, step 1: joins the counts of pairs.cpp with the columns of impg similarity (one row per pair of sequences) and with the features
of the pair, and recomputes from the POA alignment the haplotype rows of haplotypes with more than one sequence.
Usage: 08-pairs-join.py WORKDIR SCRATCH SPECIES CPUS; writes SCRATCH/pairs.npy, SCRATCH/names.tsv, WORKDIR/tables/b.haplotypes.tsv"""
import collections, itertools, multiprocessing, sys, time, numpy as np
W, L, SP, T = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
hapl = lambda n: "#".join(n.split("#")[:2])
species = dict(l.rstrip("\n").split("\t") for l in open(SP)); regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]
raw = collections.defaultdict(list)
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.raw.bed"):
        f = l.rstrip("\n").split("\t"); raw[f[3]].append((f[0], int(f[1]), int(f[2]), f[5]))
cov = collections.defaultdict(list); span = {l.split()[3]: (l.split()[0], *map(int, l.split()[1:3])) for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")}
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.cov.tsv"): f = l.rstrip("\n").split("\t"); cov[f[0], f[1]].append((int(f[2]), int(f[3]), int(f[5]), int(f[6])))
COLS = "region i j len_i len_j msa_eq msa_x msa_split msa_gaps msa_gapbp msa_longest ed ed_eq ed_x ed_gaps ed_gapbp ed_longest af_score af_eq af_x af_gaps af_gapbp af_longest af_end msa_score msa_run15 msa_run20 msa_run30 af_run15 af_run20 af_run30 msa_good45 msa_good48 af_good45 af_good48 intersection jaccard cosine dice identity outgroups inv_i inv_j sequences minus rows cov_i cov_j cov_both region_bp species".split()
FAR = {"Saccharomyces cerevisiae": 0, "Saccharomyces paradoxus": 1, "Saccharomyces eubayanus": 2, "Saccharomyces kudriavzevii": 2}  # the farther species of the pair
def table(p):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t"); ix = [h.index(c) for c in ("group.a", "group.b", "group.a.length", "group.b.length", "intersection", "jaccard.similarity", "cosine.similarity", "dice.similarity", "estimated.identity")]
        return {(v[ix[0]], v[ix[1]]): [float(v[i]) for i in ix[2:]] for v in (l.rstrip("\n").split("\t") for l in f)}
def runs(state):  # gap events: entries into state 1 or 2 from any other state
    return int(((state != np.r_[-1, state[:-1]]) & ((state == 1) | (state == 2))).sum())
def group(ca, cb):
    na, nb = ca.sum(0), cb.sum(0); cov = np.minimum(na, nb); st = np.where(na > 0, np.where(nb > 0, 0, 2), np.where(nb > 0, 1, 3)); out = []
    for hit, s in ((np.minimum((ca * cb).sum(0), cov), st), (np.minimum(ca, cb).sum(0), st[st != 3])):  # the rule of impg, then the shared bases of the two sets
        m, g = int(hit.sum()), runs(s); out += [m, int(cov.sum()) - m, g]
    return out
def region(a):
    k, r, P = a; o = f"{L}/impg/{r}"; S = [l.split() for l in open(f"{o}/maf") if l.startswith("s ")]; N, inv, V = [], [], []; rc, ra, rb = span[r]
    for s in S:
        st, n, tot = int(s[2]), int(s[3]), int(s[5]); b = st if s[4] == "+" else tot - st - n; N.append(f"{s[1]}:{b}-{b + n}")
        own, opp = np.zeros(n, bool), np.zeros(n, bool)
        for c, x, y, z in raw[r]:
            if c == s[1] and x < b + n and y > b: (own if z == s[4] else opp)[max(x - b, 0):y - b] = True
        inv.append(int((opp & ~own).sum())); v = np.zeros(rb - ra, bool); V.append(v)  # part of the region that the alignments of this homolog cover
        for x, y, p, q in cov[r, s[1]]:
            if x < b + n and y > b: v[max(p - ra, 0):q - ra] = True
        if s[1] == rc: v[max(b - ra, 0):max(b + n - ra, 0)] = True  # the region itself
    I = table(f"{o}/ind"); H = [hapl(x) for x in N]; copies = collections.Counter(H); out = np.zeros((len(P), len(COLS))); bad = 0
    for q, p in enumerate(P):
        i, j = p[0], p[1]; v = I.get((N[i], N[j]), [p[2], p[3], 0, 0, 0, 0, 0]); m, x, g = p[4], p[5], p[6]
        bad += (v[0], v[1], v[2]) != (p[2], p[3], m) or abs(v[6] - (m / (m + x + g) if m else 0)) > 1e-6
        sp = sum(species[H[z]] != "Saccharomyces cerevisiae" for z in (i, j))
        out[q] = [k, *p, *v[2:], sp, inv[i], inv[j], max(copies[H[i]], copies[H[j]]), S[i][4] == "-" or S[j][4] == "-", len(S), V[i].sum(), V[j].sum(), (V[i] & V[j]).sum(), rb - ra, max(FAR[species[H[z]]] for z in (i, j))]
    hp = []; many = [h for h in copies if copies[h] > 1]
    if many:
        M = np.array([np.frombuffer(s[6].encode(), np.uint8) for s in S]); hp = []; G = table(f"{o}/hap"); C = {}
        for h in copies: z = M[[i for i, y in enumerate(H) if y == h]]; C[h] = np.array([(z == ord(b)).sum(0) for b in "ACGTN"])
        af = {(p[0], p[1]): p for p in P}
        for a, b in itertools.combinations(sorted(copies), 2):
            if copies[a] == 1 and copies[b] == 1: continue
            v = G.get((a, b), [C[a].sum(), C[b].sum(), 0, 0, 0, 0, 0]); c = group(C[a], C[b]); A, B = ([i for i, y in enumerate(H) if y == h] for h in (a, b))
            if len(A) > len(B): A, B = B, A
            pr = lambda i, j: af[min(i, j), max(i, j)]; best = max(itertools.permutations(B, len(A)), key=lambda q: sum(pr(i, j)[17] for i, j in zip(A, q))) if len(B) <= 7 else None
            if best is None: raise SystemExit(f"{r}: {len(B)} sequences of one haplotype")
            z = np.sum([pr(i, j) for i, j in zip(A, best)], 0)
            hp.append([r, a, b, copies[a], copies[b], *v, *c, int(z[17]), int(z[18]), int(z[19]), max(pr(i, j)[17] / sum(pr(i, j)[17:20]) for i in A for j in B)])
    return out, N, bad, hp
def blocks():
    cur, P = None, []; order = {r: k for k, r in enumerate(regions)}
    with open(f"{L}/pairs.tsv") as f:
        next(f)
        for l in f:
            v = l.rstrip("\n").split("\t")
            if v[0] != cur:
                if P: yield order[cur], cur, P
                cur, P = v[0], []
            P.append([int(x) for x in v[1:]])
    yield order[cur], cur, P
with multiprocessing.Pool(T) as p, open(f"{L}/names.tsv", "w") as nf, open(f"{W}/tables/b.haplotypes.tsv", "w") as hf:
    print("region a b sequences_a sequences_b length_a length_b intersection jaccard cosine dice identity rule_matches rule_mismatches rule_gaps set_matches set_mismatches set_gaps ksw2_matches ksw2_mismatches ksw2_gaps ksw2_best_pair".replace(" ", "\t"), file=hf)
    X, bad, seen = [], 0, 0
    for (k, (o, N, b, hp)) in enumerate(p.imap(region, blocks(), 2)):
        X.append(o); bad += b; seen += 1; r = regions[int(o[0, 0])]
        for i, n in enumerate(N): print(r, i, n, sep="\t", file=nf)
        for h in hp: print(*(f"{x:.7f}" if isinstance(x, float) and x != int(x) else int(x) if isinstance(x, (float, np.integer)) else x for x in h), sep="\t", file=hf)
        if seen % 200 == 0: log(f"{seen} regions")
X = np.concatenate(X); np.save(f"{L}/pairs.npy", X); open(f"{L}/pairs.cols", "w").write(" ".join(COLS))
log(f"end: {seen} regions with pairs of {len(regions)}, {len(X)} pairs, {bad} pairs where the POA alignment does not give the lengths, intersection and identity that impg reports")
