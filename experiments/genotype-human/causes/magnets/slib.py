# SYNG calls rebuilt from the dumps: features of every candidate (syncmers, adjacent pairs), sqrt(ln(H/n)) weights, cosine and tie rule of impg (genotyping.rs run_dense_cosine_search, genotype.rs rank_syng_sqrt_idf)
import collections, glob, io, math, re, tarfile
import numpy as np
D = "/moosefs/guarracino/impg-paper/genotype-human-new/dump"
rx = re.compile(r".*(chr.*)\.tsv")
def split(n): c, x = n.split("(")[0].rsplit(":", 1); a, b = x.split("-"); return c, int(a), int(b)
def walks(t, c, only=None):   # walks of the first person of the chromosome: region -> [(contig, start, end, strand, [signed syncmers])]
    o = {}
    with tarfile.open(sorted(glob.glob(f"{D}/{t}/{c}.*.tar.gz"))[0]) as T:
        for m in T:
            if "grch38" not in m.name: continue
            r = rx.sub(r"\1", m.name)
            if only and r not in only: continue
            o[r] = [(f[1], int(f[2]), int(f[3]), f[4], [int(x) for x in f[5].split(",")]) for f in (l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W")]
    return o
def counts(t, c, s, only=None):   # region -> (reads per syncmer, reads per pair, masked syncmers)
    o = {}
    with tarfile.open(f"{D}/{t}/{c}.{s}.tar.gz") as T:
        for m in T:
            if "grch38" not in m.name: continue
            r = rx.sub(r"\1", m.name)
            if only and r not in only: continue
            N = {}; E = {}; X = set()
            for l in io.TextIOWrapper(T.extractfile(m)):
                f = l.split("\t")
                if l[0] == "N":
                    N[int(f[1])] = int(f[2])
                    if f[3][0] == "1": X.add(int(f[1]))
                elif l[0] == "E": E[tuple(map(int, f[1].split(",")))] = math.floor(float(f[2]) + .5)
            o[r] = (N, E, X)
    return o
def feats(w): f = collections.Counter(abs(k) for k in w); f.update(min((i, j), (-j, -i)) for i, j in zip(w, w[1:])); return f
class Reg:   # one region: feature matrix of the candidates without the masked syncmers and their pairs
    def __init__(s, W, X):
        s.names = [x[:4] for x in W]; F = [feats(x[4]) for x in W]; s.F = F; s.X = X; s.H = len(F); s.anch = [len(set(x[4])) for x in W]
        car = collections.Counter(k for f in F for k in f); ok = lambda k: k not in X if isinstance(k, int) else abs(k[0]) not in X and abs(k[1]) not in X
        s.keys = [k for k in car if ok(k)]; s.car = np.array([car[k] for k in s.keys]); s.w = np.log(s.H / s.car); s.ix = {k: i for i, k in enumerate(s.keys)}; s.isn = np.array([isinstance(k, int) for k in s.keys], bool)
        s.M = np.zeros((s.H, len(s.keys)))
        for i, f in enumerate(F):
            for k, v in f.items():
                if k in s.ix: s.M[i, s.ix[k]] = v
        s.paths = [x[0] for x in W]; s.two = np.array([[a == b and i != j for j, b in enumerate(s.paths)] for i, a in enumerate(s.paths)])
        s.allcar = car
    def x(s, N, E): return np.array([(N if isinstance(k, int) else E).get(k, 0) for k in s.keys], float)
    def setw(s, w=None):   # norms of the pairs for a weight vector
        w = s.w if w is None else w; g = (s.M * w) @ s.M.T; d = np.diag(g); return w, d[:, None] + d[None, :] + 2 * g
    def score(s, x, W=None):   # cosine of every pair, as similarity matrix (upper triangle valid); a sample without reads on weighted features is ranked without weights, as impg
        w, n2 = W or s.setw(); sn = float((w * x * x).sum())
        if sn == 0: w, n2 = s.setw(np.ones(len(s.keys))); sn = float((x * x).sum())
        if sn == 0: return None
        d = s.M @ (w * x); return (d[:, None] + d[None, :]) / np.sqrt(np.maximum(n2, 1e-300) * sn), d, w, sn
    def call(s, x, W=None, eps=1e-12):   # called pair and the pairs tied with it
        r = s.score(x, W)
        if r is None: return None, []
        c, d, w, sn = r; c = np.where(s.two, -1, c); m = c.max(); T = np.argwhere(np.triu(c >= m - eps)); one = (s.M @ (w * x)) / np.sqrt(np.maximum((s.M * s.M) @ w, 1e-300) * sn)
        rank = {i: k for k, i in enumerate(sorted(range(s.H), key=lambda i: (-round(one[i], 13), s.names[i][0], s.names[i][1])))}
        key = lambda p: (-round((d[p[0]] + d[p[1]]) / max(d.max(), 1e-300), 11), tuple(sorted((rank[p[0]], rank[p[1]]))))
        T = sorted(map(tuple, T), key=key); a, b = T[0]; return ((a, b) if rank[a] <= rank[b] else (b, a)), T
def ov(names, n):   # candidate that overlaps the named sequence most
    c, a, b = split(n); z = [(min(b, y[2]) - max(a, y[1]), i) for i, y in enumerate(names) if y[0] == c]; return max(z)[1] if z and max(z)[0] > 0 else None
