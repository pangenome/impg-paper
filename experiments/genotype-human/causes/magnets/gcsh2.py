# GCSH: the same syncmer of GRCh38 in the two CMRG indexes: masked or not, reads, carriers
import io, tarfile, glob, statistics as st
import os
from concurrent.futures import ProcessPoolExecutor
import slib; from s2 import *
r = "chr16_81081641_81096825"; c = "chr16"
with ProcessPoolExecutor(int(os.environ["J"])) as ex:
    for t, pt in (("cmrg-hprc", "cmrg-hprc"), ("cmrg-hgsvc", "cmrg-hgsvc"), ("cmrg-new", "cmrg-hgsvc")):
        T = tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{pt}/{c}.*.tar.gz"))[0]); m = next(x for x in T if x.name.endswith(r + ".tsv")); W = [l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W"]
        g = next(f for f in W if f[1].startswith("grch38#")); P = [tuple(map(int, y.split(":"))) for y in g[5].split(",")]; near = [(k, x) for k, x in P if 81086060 <= x <= 81086230]
        rows, best = allrows(); Q = sorted({q for q, x in rows[t]["SYNG"] if x == r}); D2 = dict(zip(Q, ex.map(counts, [t] * len(Q), [c] * len(Q), Q, [{r}] * len(Q))))
        X = D2[Q[0]][r][2]; print("==", t, "candidates", len(W), "syncmers of GRCh38 around the run of A", len(near), ", those with a median of 100 reads or more:")
        for k, x in near:
            k = abs(k); n = [D2[q][r][0].get(k, 0) for q in Q]
            if st.median(n) >= 100: print("   syncmer", k, "position", x, "masked" if k in X else "not masked", "on", sum(any(abs(int(y.split(":")[0])) == k for y in f[5].split(",")) for f in W), "candidates | reads per person: median", st.median(n), "max", max(n))
