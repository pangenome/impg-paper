# which panel sequences would be a right call (QV > 33) for every true haplotype of the six tests, and which panel sequences are the same sequence. QV as compute_qv of COSIGT: -10 log10(max(0.5, edits) / alignment length), sequences on the strand of GRCh38 (106-new-best.py seqs)
# goodmat.py PANEL JOBS -> good.PANEL.pkl: region -> (panel names, lengths, class of equal sequences, {true name: (row of booleans over the panel, edits up to the limit or -1)})
import sys, gzip, glob, os, pickle, time, hashlib
sys.path.insert(0, "../pylib"); import edlib, numpy as np
from concurrent.futures import ProcessPoolExecutor
M = "/moosefs/guarracino/impg-paper"; C = M + "/genotype-human-cross"; L38 = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/cosigt-run/results"
RD = {"cmrg-hgsvc": C + "/cmrg-hgsvc/cosigt-run/results", "sv-hprc": C + "/sv-hprc/cosigt-run/results", "cmrg-hprc": L38, "sv-hgsvc": M + "/genotype-human-sv/cosigt-run/results"}
TRUTH = {"cmrg-hgsvc": ["cmrg-hgsvc", "cmrg-hprc"], "sv-hprc": ["sv-hprc", "sv-hgsvc"], "cmrg-hprc": ["cmrg-hprc"], "sv-hgsvc": ["sv-hgsvc"]}   # people of the panel and new people
RC = str.maketrans("ACGTN", "TGCAN"); TH = 10 ** -3.3
def seqs(R, c, r):
    d, n = {}, None
    with gzip.open(f"{R}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz", "rt") as f:
        for l in f:
            if l[0] == ">": n = l[1:].split()[0]; d[n] = []
            else: d[n].append(l.strip().upper())
    d = {n: "".join(x) for n, x in d.items()}; g = next(x for n, x in d.items() if n.startswith("grch38#")); F, V = ({s[i:i + 31] for i in range(len(s) - 30)} for s in (g, g.translate(RC)[::-1]))
    for n, s in d.items():
        q = [s[i:i + 31] for i in range(0, len(s) - 30, 20)]
        if sum(x in V for x in q) > sum(x in F for x in q): d[n] = s.translate(RC)[::-1]
    return d
def region(a):
    p, r = a; c = r.split("_")[0]; P = seqs(RD[p], c, r); names = list(P); cl = {}; ids = [cl.setdefault(hashlib.md5(P[n].encode()).hexdigest(), len(cl)) for n in names]; o = {}; rep = {}
    for i, k in enumerate(ids): rep.setdefault(k, names[i])
    for q in TRUTH[p]:
        T = P if q == p else seqs(RD[q], c, r)
        for n, t in T.items():
            if n in o or n.startswith("grch38#") or n.startswith("chm13") or n.startswith("CHM13"): continue
            e = {}
            for k, m in rep.items():
                s = P[m]; k0 = int(TH * (max(len(s), len(t)) + 200)) + 1
                e[k] = 0 if s == t else -1 if abs(len(s) - len(t)) > k0 else edlib.align(s, t, mode="NW", task="distance", k=k0)["editDistance"]
            g = {}
            for k, m in rep.items():
                x = e[k]; s = P[m]
                if x < 0: g[k] = False; continue
                lo, hi = max(len(s), len(t)), min(len(s), len(t)) + x; y = max(x, .5)   # shortest and longest possible alignment
                a1, a2 = y / max(lo, 1) < TH, y / max(hi, lo) < TH
                if a1 != a2: a1 = y / sum(int(z) for z in __import__("re").findall(r"\d+", edlib.align(s, t, mode="NW", task="path")["cigar"])) < TH
                g[k] = a1
            o[n] = (np.array([g[k] for k in ids]), np.array([e[k] for k in ids], np.int32))
    return r, names, [len(P[n]) for n in names], ids, o
if __name__ == "__main__":
    p, nj = sys.argv[1], int(sys.argv[2]); R = sorted((f.split("/")[-2] for f in glob.glob(f"{RD[p]}/bedtools/getfasta/chr*/*/*.fasta.gz")), key=lambda r: int(r.split("_")[1]) - int(r.split("_")[2])); only = sys.argv[3:]
    if only: R = [r for r in R if r in only]
    t0 = time.time(); G = {}; print(time.strftime("%F %T %Z"), p, "regions", len(R), flush=True)
    with ProcessPoolExecutor(nj) as x:
        for r, *v in x.map(region, [(p, r) for r in R]):
            G[r] = v
            if len(G) % 50 == 0: print(len(G), round(time.time() - t0), "s", flush=True)
    pickle.dump(G, open(f"good.{p}.pkl.tmp", "wb")); os.rename(f"good.{p}.pkl.tmp", f"good.{p}.pkl") if not only else None; print(time.strftime("%F %T %Z"), p, "done", len(G), "regions, sequences", sum(len(v[0]) for v in G.values()), "distinct", sum(max(v[2]) + 1 for v in G.values()), "true haplotypes", sum(len(v[3]) for v in G.values()))
