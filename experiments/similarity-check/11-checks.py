#!/usr/bin/env python3
"""Checks of the inputs of the tests. (1) The sequences in the POA alignment (impg query -o maf, the sequences of pairs.cpp) and in
impg query -o fasta against the bases cut from the FASTA by their coordinates, without impg. (2) Homologs of the MAF that the FASTA of impg
holds with other ends, because it keeps the two strands apart: two_strands counts those with records of both strands and the same span. (3) Rows of haplotypes with one sequence against the rows without groups.
(4) N bases in the homologs: a mismatch against every base for impg, edlib and pairs.cpp. Usage: 11-checks.py WORKDIR SCRATCH FASTA CPUS; writes WORKDIR/tables/b.checks.tsv"""
import collections, multiprocessing, sys, time
W, L, FA, T = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
fai = {f[0]: tuple(map(int, f[1:5])) for f in (l.rstrip("\n").split("\t") for l in open(FA + ".fai"))}
RC = str.maketrans("ACGTN", "TGCAN"); hapl = lambda n: "#".join(n.split("#")[:2])
def cut(f, c, a, b, z):  # bases a to b of a sequence from the offsets of the .fai
    n, off, w, lw = fai[c]; f.seek(off + a // w * lw + a % w); s = f.read((b - 1) // w * lw + (b - 1) % w - (a // w * lw + a % w) + 1).replace(b"\n", b"").decode().upper()
    if len(s) != b - a or b > n: raise SystemExit(f"{c}:{a}-{b}: {len(s)} bases")
    return s[::-1].translate(RC) if z == "-" else s
def table(p):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t"); a, b = h.index("group.a"), h.index("group.b")
        return {(v[a], v[b]): v[b + 1:] for v in (l.rstrip("\n").split("\t") for l in f)}
H = "region maf_rows maf_differs fasta_records fasta_differs maf_not_in_fasta two_strands one_sequence_rows one_sequence_rows_differ one_sequence_rows_missing n_bases sequences_with_n".split()
def region(r):
    o = f"{L}/impg/{r}"; M, F, n = {}, {}, collections.Counter()
    with open(FA, "rb") as f:
        for l in open(f"{o}/maf"):
            if l.startswith("s "):
                _, c, st, k, z, tot, s = l.split(); st, k = int(st), int(k); a = st if z == "+" else int(tot) - st - k; M[c, a, a + k, z] = s.replace("-", "")
        for x in open(f"{o}/fasta").read().split(">")[1:]:
            h, s = x.split("\n", 1); z = "-" if h.endswith("/rc") else "+"; c, p = h.removesuffix("/rc").rsplit(":", 1); a, b = map(int, p.split("-")); F[c, a, b, z] = s.replace("\n", "")
        dm, df = (sum(cut(f, *k) != s.upper() for k, s in D.items()) for D in (M, F))
    far = M.keys() - F.keys(); two = 0
    for c, a, b, z in far: x = [k for k in F if k[0] == c and k[1] < b and k[2] > a]; two += {k[3] for k in x} == {"+", "-"} and (min(k[1] for k in x), max(k[2] for k in x)) == (a, b)
    name = {}; [name.setdefault(hapl(c), []).append(f"{c}:{a}-{b}") for c, a, b, z in M]; one = {x[0]: h for h, x in name.items() if len(x) == 1}
    I, G = table(f"{o}/ind"), table(f"{o}/hap"); rows = {(one[a], one[b]): v for (a, b), v in I.items() if a in one and b in one}; g = {k: v for k, v in G.items() if len(name[k[0]]) == len(name[k[1]]) == 1}
    return [r, len(M), dm, len(F), df, len(far), two, len(rows), sum(g.get(k, v) != v for k, v in rows.items()), len(rows.keys() ^ g.keys()), *(lambda n: (sum(n), sum(x > 0 for x in n)))([s.upper().count("N") for s in M.values()])]
R = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]
with multiprocessing.Pool(T) as p, open(f"{W}/tables/b.checks.tsv", "w") as f:
    print(*H, sep="\t", file=f); S = [0] * len(H); k = n2 = 0
    for v in p.imap(region, R, 4): print(*v, sep="\t", file=f); S = [a + b for a, b in zip(S, [1, *v[1:]])]; k += v[5] > 0; n2 += v[11] > 1
log(f"{S[0]} regions; " + ", ".join(f"{h} {v}" for h, v in zip(H[1:], S[1:])) + f"; {k} regions with a homolog that the FASTA cuts elsewhere; {n2} regions where two or more homologs hold N")
