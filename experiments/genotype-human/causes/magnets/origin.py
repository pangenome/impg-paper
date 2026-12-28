# FastGA, wfmash, COSIGT, magnets where extra reads push the wrong pair (hap.classes.tsv of final.py, without the pile-up of USP14): which reads lie on the extra nodes of the magnet? We align the recruited reads of the person again (bwa-mem2, gfainject), take the reads on the decisive extra nodes and ask (1) are their 150 bases in the person's own two sequences of the region, in another panel sequence, or in none (a mismatch), (2) mapping quality and mate on GRCh38 in the CRAM of the 1000 Genomes, (3) edits and clipped ends in the best alignment to the panel
# control: all reads of the region of the same person. origin.py JOBS OUT PROGRAMS [REGION...] -> OUT.tsv (one row per person, region and program), sums. With REGION all wrong people of the region that are not ties, HAPS=table with their classes
import sys, csv, collections, gzip, re, subprocess, time, glob, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
from perfect import *; from ideal import hashK, CODE, Spell, K
M = "/moosefs/guarracino/impg-paper"; CI = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp"; RR = {"cmrg-hgsvc": M + "/genotype-human-cross/cmrg-hgsvc/recruit", "cmrg-new": M + "/genotype-human-new/cmrg-new/recruit", "sv-hgsvc": M + "/genotype-human-sv/recruit", "sv-hprc": M + "/genotype-human-cross/sv-hprc/recruit", "sv-new": M + "/genotype-human-new/sv-new/recruit", "cmrg-hprc": CI + "/genotype-human/holdout/recruit"}; PILOT = {"HG00438", "HG00621", "HG00673", "HG00733", "HG00735"}
def files(t, r, q):
    if t == "cmrg-hprc" and q in PILOT: L = CI + "/genotype-human/cosigt-run/results"; c = r.split("_")[0]; return f"{L}/samtools/fasta/{q}/{c}/{r}/{r}.mapped.fasta.gz", f"{L}/kfilt/{q}/{c}/{r}/{r}.unmapped.fasta.gz"
    return f"{RR[t]}/{q}/{r}.mapped.fa.gz", f"{RR[t]}/{q}/{r}.unmapped.fa.gz"
def cram(q): L = [f for f in glob.glob(f"{M}/genotype-human*/cram/{q}*.cram") + glob.glob(f"{M}/genotype-human*/*/cram/{q}*.cram") if os.path.exists(f + ".crai")]; return L[0] if L else None
def job(a):
    t, p, r, Q = a; z = CaseG(t, p, r, set(Q)); g, ix = where(t, p, r); s = Spell(z); O = seqs(RD[OWN[t]], r.split("_")[0], r); w = z.w; o = []; c, x0, x1 = r.split("_"); x0, x1 = int(x0), int(x1)
    H = lambda x: hashK(CODE[np.frombuffer(x.encode(), np.uint8)]); num = [int(n.replace("node.", "")) if n.replace("node.", "").isdigit() else n for n in z.nd]
    for q in Q:
        v = z.P[q]; x = v["x"]; ex, T2, d = z.expected(v); P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)); E = np.flatnonzero((P > T2) & (w > 0) & (x > 1.5 * ex + .5 * d) & (D1 > 1e-12))
        if not len(E): o.append((t, p, r, q, 0)); continue
        f = f"{Y}/tmp/origin.{t}.{p}.{r}.{q}"; mp, un = files(t, r, q); sh(f"cat {mp} {un} > {f}.fa.gz; {im(BWA)} {CB} mem -t 1 -p -h 10000 -c 500 {ix} {f}.fa.gz > {f}.sam 2> /dev/null; {im(GFI)} gfainject --gfa {g} --sam {f}.sam --alt-hits 10000 2> /dev/null | gzip -1 > {f}.gaf.gz"); R = {}; ed = {}; un_ = set(); h = None
        for k, fn in enumerate((mp, un)):
            for l in gzip.open(fn, "rt"):
                if l[0] == ">": h = l[1:].split()[0]
                else: R[h] = R.get(h, "") + l.strip().upper(); un_.add(h) if k else None
        for l in open(f + ".sam"):
            if l[0] != "@":
                y = l.split("\t", 12); fl = int(y[1])
                if not fl & 0x904: ed[y[0] + ("/1" if fl & 64 else "/2" if fl & 128 else "")] = (int(re.search(r"\tNM:i:(\d+)", l).group(1)), "S" in y[5])
        share = dict(zip(E.tolist(), (D1[E] / D1[E].sum()).tolist())); of = {str(num[i]): i for i in E}; rx = re.compile(r"[<>]([^<>]+)"); n = collections.Counter(); hit = collections.defaultdict(collections.Counter)
        for l in gzip.open(f + ".gaf.gz", "rt"):
            y = l.split("\t", 6); k = (y[0], y[2], y[3]); n[k] += 1
            for m in of.keys() & rx.findall(y[5]): hit[k][of[m]] += 1
        [os.remove(f + e) for e in (".fa.gz", ".gaf.gz", ".sam")]; own = set(np.concatenate([H(O[a]) for a in v["tr"]]).tolist()); W = collections.defaultdict(float); tot = collections.Counter(); al = {}; cf = cram(q); rd = lambda k: k if k in R else next(k + e for e in ("/1", "/2") if k + e in R)   # a read without its mate loses the /1 or /2
        for k, y in hit.items():   # weight of a read = its share of the coverage of each extra node x the push of the node
            for i, m in y.items(): tot[i] += m / n[k]
        for k, y in hit.items(): W[k[0]] += sum(share[i] * m / n[k] / tot[i] for i, m in y.items())
        if cf:
            for l in subprocess.run(["samtools", "view", "-F", "0x900", "--input-fmt-option", "required_fields=0x1ff", cf, f"{c}:{max(1, x0 - 1000)}-{x1 + 1000}"], capture_output=True, text=True, check=True).stdout.splitlines(): b = l.split("\t"); fl = int(b[1]); al[b[0] + ("/1" if fl & 64 else "/2")] = (int(b[4]) == 0, not fl & 8 and not (b[6] in ("=", c) and abs(int(b[7]) - int(b[3])) < 2000))
        def kind(k):   # own, other panel sequence, mismatch; mapping quality 0, mate elsewhere, not aligned, 2 or more edits, clipped
            sq = R[rd(k)]; h = H(sq)[0] if len(sq) == K else None; e = "" if h is None else "own" if int(h) in own else "panel" if s.u[min(np.searchsorted(s.u, h), len(s.u) - 1)] == h else "mismatch"; m = al.get(rd(k)); return e, None if m is None else m[0], None if m is None else m[1], rd(k) in un_, ed[k][0] > 1, ed[k][1]
        def sums(L):   # [(weight, kind)]
            A = sum(a for a, _ in L if _[0]); B = sum(a for a, _ in L if _[1] is not None); T = sum(a for a, _ in L); return [f"{sum(a for a, y in L if y[0] == e) / A:.3f}" if A else "" for e in ("own", "panel", "mismatch")] + ([f"{sum(a for a, y in L if y[1]) / B:.3f}", f"{sum(a for a, y in L if y[2]) / B:.3f}"] if B else ["", ""]) + [f"{sum(a for a, y in L if y[i]) / T:.3f}" if T else "" for i in (3, 4, 5)]
        allr = list({k[0] for k in n}); o.append((t, p, r, q, len(E), int(z.ln[E].sum()), len(W), f"{np.median(x[E]) / d:.2f}", *sums([(a, kind(k)) for k, a in W.items()]), len(allr), *sums([(1, kind(k)) for k in allr])))
    return o
if __name__ == "__main__":
    t0 = time.time(); pg = sys.argv[3].split(","); only = set(sys.argv[4:]); J = collections.defaultdict(set); NH = collections.Counter()
    for x in csv.DictReader(open(os.environ.get("HAPS", "hap.classes.tsv")), delimiter="\t"):
        if x["program"] in pg and x["test"] in os.environ.get("TESTS", " ".join(SIX)).split() and (x["class"].startswith(("extra reads, other", "extra reads, the magnet", "missing", "the magnet wins")) if not only else x["region"] in only and not x["class"].startswith(("tie", "same", "not in the graph"))): J[x["test"], x["program"], x["region"]].add(x["person"]); NH[x["test"], x["program"], x["region"], x["person"], x["class"]] += 1
    A = []
    for k, v in J.items(): u = sorted(v); n = 1 if int(k[2].split("_")[2]) - int(k[2].split("_")[1]) > 1e5 else 5; A += [(*k, u[i:i + n]) for i in range(0, len(u), n)]
    A.sort(key=lambda a: int(a[2].split("_")[1]) - int(a[2].split("_")[2])); O = []; print("people x regions", sum(len(a[3]) for a in A), "regions", len(J), flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        list(e.map(index, {(PANEL.get(t, t), p, r) if p != "COSIGT" else (t, p, r) for t, p, r in J})); print("indexes", round(time.time() - t0), "s", flush=True)
        for i, o in enumerate(e.map(job, A)): O += o; print(i + 1, "of", len(A), "parts", round(time.time() - t0), "s", flush=True) if i % 50 == 49 else None
    F = open(sys.argv[2] + ".tsv", "w"); c = ("bases_in_the_own_sequences", "only_in_other_panel_sequences", "in_none_of_them", "mapping_quality_0", "mate_elsewhere", "not_aligned", "two_or_more_edits", "clipped"); print("test", "program", "region", "person", "extra_nodes", "bases", "reads_on_them", "median_reads_per_copy", *c, "reads_of_the_region", *["all_" + y for y in c], sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    X = {y[:4]: y for y in O}; N = collections.Counter(); D = collections.defaultdict(list)
    def why(y):   # most of the coverage of the extra nodes comes from
        if y[4] == 0: return "no extra node pushes the magnet"
        g = [float(u or 0) for u in y[8:16]]; return "the person's own bases, spelled by other nodes" if g[0] >= .5 else "reads that fit more than one place of GRCh38" if max(g[3:6]) >= .5 else "reads with errors from this place" if g[2] >= .5 else "bases of another panel sequence" if g[1] >= .5 else "mixed"
    for (*k, cl), n in NH.items(): y = X[tuple(k)]; u = why(y); N[k[1], k[0], cl, u] += n; N[k[1], "all", cl, u] += n; D[k[1], u].append(y)
    f = open(sys.argv[2] + ".classes.tsv", "w"); print("program", "test", "class", "origin_of_the_extra_reads", "wrong_haplotypes", sep="\t", file=f); [print(*k, n, sep="\t", file=f) for k, n in sorted(N.items())]; [print(k[0], k[2], k[3], n, sep="\t") for k, n in sorted(N.items()) if k[1] == "all"]
    m = lambda L, i: (lambda v: f"{st.median(v):.2f}" if v else "none")([float(y[i]) for y in L if len(y) > i and y[i] != ""])
    for k, L in sorted(D.items()): print(*k, "| people x regions", len(L), *([f"median share on the extra nodes and in all reads of the region: mapping quality 0 {m(L, 11)} and {m(L, 20)}, mate elsewhere {m(L, 12)} and {m(L, 21)}, 2 or more edits {m(L, 14)} and {m(L, 23)}, clipped {m(L, 15)} and {m(L, 24)}, in no panel sequence {m(L, 10)} and {m(L, 19)}"] if len(L[0]) > 5 else []))
    print("without extra nodes", sum(y[4] == 0 for y in O), "done", round(time.time() - t0), "s")
