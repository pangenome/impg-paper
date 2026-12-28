# FastGA, wfmash, COSIGT, every magnet that is not a tie: we make error-free reads from the person's own two sequences of the region and run the same steps (bwa-mem2, gfainject, gafpack). Does the magnet still win, and do the extra and the missing reads come back? Then the aligner and the graph make them, not the sequencing and not other places of the human reference
# reads: pairs of 150 bases at the two ends of fragments of 450 bases, one fragment every 10 bases (SV tests every 20), single reads at the two ends of the region. Own sequences: the panel FASTA, for the new people the FASTA of the test that has them in the panel
# the new people (their sequences are not in the panel, so ideal.py does not fit them), and with TESTS=... the same for people of the panel, to check ideal.py
# perfect.py JOBS OUT PROGRAMS HAP.tsv -> OUT.tsv, reads per node in perfect/PROGRAM/TEST/REGION/PERSON.gz
import sys, csv, collections, gzip, subprocess, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from g2 import *; from goodmat import RD, seqs
OWN = {t: {"cmrg-new": "cmrg-hprc", "sv-new": "sv-hgsvc"}.get(t, t) for t in SIX}; RCT = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(RCT)[::-1]; STEP = lambda t: 20 if t.startswith("sv") else 10; Y = D0 + "why-magnets"
SIF = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check/cosigt/cosigt_smk/.snakemake/singularity/"; BWA, GFI, GAFP = (SIF + x + ".simg" for x in ("4d9857c95df2fc38b7fb5cb19dfa44be", "1655442057f25b4c19bee3ecfa4e4b76", "36af7b39399e1547e8f9d9d3f88a9754"))
im = lambda x: f"apptainer -s exec --no-home -B /mnt/nvme3n1,/moosefs -e {x}"; CB = "/opt/bwa-mem2-2.2.1_x64-linux/bwa-mem2.avx2"
def sh(c): p = subprocess.run(["bash", "-c", "set -euo pipefail; " + c], capture_output=True, text=True, env={**os.environ, "APPTAINER_TMPDIR": Y + "/tmp", "TMPDIR": Y + "/tmp"}); assert p.returncode == 0, (c[:300], p.stderr[-600:])
def where(t, p, r):   # graph, index of its sequences
    pt = PANEL.get(t, t)
    if p == "COSIGT": return (Y + "/svgraphs" if pt == "sv-hgsvc" else MG[pt]) + f"/cosigt/{r}/view/{r}.gfa.gz", f"{Y}/cos/{t}/{r}/idx"
    return f"{MG[pt]}/{AL[p]}/{r}/g.gfa", f"{Y}/perfect/idx/{pt}.{p}.{r}"
def index(a):
    t, p, r = a; g, ix = where(t, p, r)
    if os.path.exists(ix + ".bwt.2bit.64"): return
    assert p != "COSIGT", a; sq = {}   # the sequences spelled by the paths of the graph, as gfa_paths.py
    with open(g) as f, open(ix + ".fa", "w") as o:
        for l in f:
            y = l.rstrip("\n").split("\t")
            if y[0] == "S": sq[y[1]] = y[2]
            elif y[0] == "P": print(f">{y[1]}\n" + "".join(sq[x[:-1]] if x[-1] == "+" else rc(sq[x[:-1]].upper()) for x in y[2].split(",")), file=o)
    sh(f"{im(BWA)} {CB} index -p {ix} {ix}.fa"); os.remove(ix + ".fa")
def fasta(S, f, k):
    with open(f, "w") as o:
        for h, s in enumerate(S):
            n = len(s)
            for u in range(0, n - 149, k):
                print(f">h{h}_{u}/1\n{s[u:u + 150]}", file=o)
                if u + 450 <= n: print(f">h{h}_{u}/2\n{rc(s[u + 300:u + 450])}", file=o)
            for u in range(0, min(300, n - 149), k): print(f">h{h}_{u}s/2\n{rc(s[u:u + 150])}", file=o)
def job(a):
    t, p, r, Q = a; z = CaseG(t, p, r, {q for q, _ in Q}); g, ix = where(t, p, r); O = seqs(RD[OWN[t]], r.split("_")[0], r); d = f"{Y}/perfect/{p}/{t}/{r}"; os.makedirs(d, exist_ok=True); o = []; w = z.w; done = {}
    for q, m in Q:
        v = z.P[q]; f = f"{d}/{q}"
        if q not in done:
            if not os.path.exists(f + ".gz"):
                fasta([O[n] for n in v["tr"]], f + ".fa", STEP(t)); sh(f"{im(BWA)} {CB} mem -t 1 -p -h 10000 -c 500 {ix} {f}.fa 2> /dev/null | {im(GFI)} gfainject --gfa {g} --sam - --alt-hits 10000 2> /dev/null | gzip -1 > {f}.gaf.gz; {im(GAFP)} gafpack --gfa {g} --gaf {f}.gaf.gz --len-scale --weight-queries | gzip > {f}.tmp"); os.remove(f + ".fa"); os.remove(f + ".gaf.gz"); os.rename(f + ".tmp", f + ".gz")
            h = dict(zip(*[l.rstrip("\n").split("\t")[1:] for l in gzip.open(f + ".gz", "rt")][:2])); xs = np.array([float(h[k if k in h else "node." + k]) for k in z.nd]); x = v["x"]; ex, T2, dr = z.expected(v); es, _, ds = z.expected({**v, "x": xs}); P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; C = z.score(xs); ok, c = z.right(xs, v); df = (P != T2) & (w > 0); to, co = df & (T2 > P), df & (P > T2); n1, n2 = to & (x < .5 * ex), co & (x > 1.5 * ex + .5 * dr)
            done[q] = (int(ok), int(C[tuple(v["rf"])] >= C[tuple(v["cl"])] - 1e-12), int(sorted(c) == sorted(v["cl"])), f"{ds:.1f}", int(n1.sum()), int((n1 & (xs < .5 * es)).sum()), int(n2.sum()), int((n2 & (xs > 1.5 * es + .5 * ds)).sum()), int((n2 & (T2 == 0)).sum()), f"{np.median(xs[n2] / ds):.2f}" if n2.any() else "", f"{np.median(x[n2] / dr):.2f}" if n2.any() else "")
        o.append((t, p, r, m, q, *done[q]))
    return o
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list); pg = sys.argv[3].split(","); only = set(sys.argv[5:]); TS = os.environ.get("TESTS", "cmrg-new sv-new").split()
    for x in csv.DictReader(open(sys.argv[4]), delimiter="\t"):
        if x["program"] in pg and x["test"] in TS and x["class"] not in ("tie", "not in the graph", "no reads per node") and (not only or x["region"] in only): J[x["test"], x["program"], x["region"]].append((x["person"], x["magnet"]))
    os.makedirs(Y + "/perfect/idx", exist_ok=True); A = []
    for k, v in J.items(): u = sorted({q for q, _ in v}); n = 1 if int(k[2].split("_")[2]) - int(k[2].split("_")[1]) > 1e5 else 5; A += [(*k, [y for y in v if y[0] in set(u[i:i + n])]) for i in range(0, len(u), n)]
    A.sort(key=lambda a: int(a[2].split("_")[1]) - int(a[2].split("_")[2])); O = []; print("wrong haplotypes", sum(len(v) for v in J.values()), "people x regions", sum(len({q for q, _ in v}) for v in J.values()), "regions", len(J), flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        list(e.map(index, {(PANEL.get(t, t), p, r) if p != "COSIGT" else (t, p, r) for t, p, r in J})); print("indexes", round(time.time() - t0), "s", flush=True)
        for i, o in enumerate(e.map(job, A)): O += o; print(i + 1, "of", len(A), "parts", round(time.time() - t0), "s", flush=True) if i % 50 == 49 else None
    F = open(sys.argv[2] + ".tsv", "w"); print("test", "program", "region", "magnet", "person", "right_call_with_perfect_reads", "true_pair_over_called_pair", "same_wrong_call", "depth", "short_nodes_only_true_pair", "short_with_perfect_reads_too", "extra_nodes_only_magnet", "extra_with_perfect_reads_too", "of_the_extra_nodes_absent_in_the_true_pair", "median_reads_per_copy_perfect", "median_reads_per_copy_real", sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    for p in pg:
        for t in (*SIX, "all"):
            v = [y for y in O if y[1] == p and t in (y[0], "all")]; u = {(y[0], y[2], y[4]): y for y in v}.values()
            if v: print(p, t, "wrong haplotypes", len(v), "| perfect reads: right call", sum(y[5] for y in v), "true pair over the called pair", sum(y[6] for y in v), "same wrong call", sum(y[7] for y in v), "| people x regions", len(u), "short nodes", sum(y[9] for y in u), "short with perfect reads too", sum(y[10] for y in u), "| extra nodes", sum(y[11] for y in u), "extra with perfect reads too", sum(y[12] for y in u))
    print("done", round(time.time() - t0), "s")
