# Second reading of magnets/: four controls and one cause that magnets/ does not have. Needs the work folder of magnets/go.sh (calls, right, perm) and PYTHONPATH=causes/magnets
# other people   cmrg-hgsvc and cmrg-new have the same panel and no person in common, sv-hprc and sv-new too: do the magnets of the first test attract the people of the second? By chance = wrong haplotypes x magnets / different sequences of the region
# GRCh38, CHM13  wrong haplotypes on the two references in CBS, in POTEH and in all other regions. Expected = 1 / different sequences of the region for each wrong haplotype
# right people   SYNG, haplotypes of the class "reads missing on pieces that the magnet lacks" (hap.classes.tsv of final.py): syncmers that the true pair has more often than the called pair and that have under half of the expected reads in one of these people. Reads over expected on them in these people and in the right people of the region, who did not choose them. Control: the other syncmers that the true pair has more often
# equal scores   FastGA, wfmash, COSIGT: right calls with a wrong pair at the same score, wrong calls with a right pair at the same score, all regions
# region ends    FastGA, wfmash, CMRG tests, haplotypes of the classes "extra reads": we align the recruited reads again (index of perfect.py) and take those on the nodes with too many reads that the called pair has more often. Do they cross an end of the region on GRCh38? If not, are they clipped, and is the clipped part errors: base quality under 20, 21-mers that fewer than two other reads of the person have? Control: the aligned part of the same reads
# magnets-check.py JOBS [others refs short equal ends] -> printed, the five parts or only the named ones. Work files of the last part in ./tmp
import csv, gzip, os, re, subprocess, sys, collections, pickle, time, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
os.environ["NOREADS"] = "1"
import maggraph; from g2 import CaseG; from magsyng import Case, walks, counts, allrows, good, base, magnets as smag, WR, PANEL, PROG, SIX, D0
TWO = {"chr21_43034066_43189189": "CBS", "chr22_15326560_15928214": "POTEH"}; W = pickle.load(open(D0 + "why-magnets/wrong.pkl", "rb")); log = lambda *x: print(time.strftime("%H:%M:%S", time.gmtime()), *x, file=sys.stderr, flush=True)
ids = lambda t, r: good(PANEL.get(t, t))[r][2]; cl = lambda t, r, i: ids(t, r)[i] if isinstance(i, int) else i
def mags(t, p, r): g = collections.defaultdict(set); [g[cl(t, r, i)].add(s) for s, i, _ in W.get((t, p, r), ())]; return {k for k, v in g.items() if len(v) >= 3}
def others(p):
    for a, b in (("cmrg-hgsvc", "cmrg-new"), ("sv-hprc", "sv-new")):
        n = h = m = k = 0; e = f = 0.
        for r in {r for t, q, r in W if (t, q) == (a, p)}:
            M = mags(a, p, r); v = W.get((b, p, r), ()) if M else (); x = len(M) / len(set(ids(a, r))); M2 = mags(b, p, r) if M else set(); n += len(v); h += sum(cl(b, r, i) in M for _, i, _ in v); e += len(v) * x; m += len(M2); k += len(M2 & M); f += len(M2) * x
        print(p, f"regions with a magnet in {a}: wrong haplotypes in {b}", n, f"on a magnet of {a}", h, f"by chance {e:.1f} | magnets in {b}", m, f"also magnets in {a}", k, f"by chance {f:.1f}")
def refs(p):
    N = collections.Counter(); E = collections.Counter()
    for (t, q, r), v in W.items():
        if q != p: continue
        nm = good(PANEL.get(t, t))[r][0]; z = TWO.get(r, "other regions"); E[z] += len(v) / len(set(ids(t, r)))
        for ref in ("grch38", "chm13"): S = {ids(t, r)[i] for i, y in enumerate(nm) if y.lower().startswith(ref)}; N[ref, z] += sum(cl(t, r, i) in S for _, i, _ in v)
    print(p, "wrong haplotypes on GRCh38 and CHM13 (expected for each):", "; ".join(f"{z} {N['grch38', z]} and {N['chm13', z]} ({E[z]:.1f})" for z in ("CBS", "POTEH", "other regions")))
MISS = {(x["test"], x["region"], x["magnet"], x["person"]) for x in csv.DictReader(open(D0 + "why-magnets/hap.classes.tsv"), delimiter="\t") if x["program"] == "SYNG" and x["class"].startswith("reads missing")}
def short(a):   # one test and chromosome, SYNG: magnet -> reads and expected reads on the short syncmers: wrong people on it, right people. The same on the other syncmers that the true pair has more often
    t, c, regs = a; X = walks(t, c, set(regs)); Q = sorted({q for q, r in allrows()[0][t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; o = []
    for r in regs:
        z = Case(t, r, X[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; ex = {q: z.expected(v)[:2] for q, v in z.P.items() if None not in v["rf"]}; sc = R.isn & (R.w > 0)
        for k, L in smag(t, r).items():
            on = {q for q, _, _ in L if q in ex and (t, r, str(k), q) in MISS}; S = np.zeros(len(R.keys), bool); O = S.copy(); ok = [q for q in ex if not z.P[q]["bad"]]
            for q in on: m = sc & (ex[q][1] > R.M[z.P[q]["cl"][0]] + R.M[z.P[q]["cl"][1]]); S |= m & (z.P[q]["x"] < .5 * ex[q][0]); O |= m
            f = lambda T, m: (sum(float(z.P[q]["x"][m & (ex[q][1] > 0)].sum()) for q in T), sum(float(ex[q][0][m & (ex[q][1] > 0)].sum()) for q in T)); o.append((t, r, len(on), int(S.sum()), f(on, S), f(ok, S), f(on, O & ~S), f(ok, O & ~S)))
    return o
CODE = np.zeros(256, np.int64); CODE[[*b"CGT"]] = 1, 2, 3; K = 21; mers = lambda s: sum(CODE[np.frombuffer(s.encode(), np.uint8)][i:i + len(s) - K + 1] << 2 * i for i in range(K)) if len(s) >= K else np.zeros(0, np.int64)
def ends(a):   # one test, program and region -> one row per person
    os.environ.pop("NOREADS", None); import origin as og; t, p, r, Q = a; z = CaseG(t, p, r, set(Q)); g, ix = og.where(t, p, r); c, x0, x1 = r.split("_"); x0, x1 = int(x0), int(x1); out = []; run8 = lambda s: re.search(r"A{8}|C{8}|G{8}|T{8}", s) is not None
    for q in Q:
        v = z.P[q]; x = v["x"]; ex, T, d = z.expected(v); E = np.flatnonzero((z.M[v["cl"][0]] + z.M[v["cl"][1]] > T) & (z.w > 0) & (x > 1.5 * ex + .5 * d)); f = f"tmp/ends.{t}.{p}.{r}.{q}"; R = {}; h = None
        if not len(E): out.append((t, p, r, q, None)); continue
        with open(f + ".fa", "w") as o:
            for fn in og.files(t, r, q):
                for l in gzip.open(fn, "rt"):
                    o.write(l)
                    if l[0] == ">": h = l[1:].split()[0]
                    else: R[h] = R.get(h, "") + l.strip().upper()
        subprocess.run(["bash", "-c", f"set -euo pipefail; {og.im(og.BWA)} {og.CB} mem -t 1 -p -h 10000 -c 500 {ix} {f}.fa > {f}.sam 2> /dev/null; {og.im(og.GFI)} gfainject --gfa {g} --sam {f}.sam --alt-hits 10000 > {f}.gaf 2> /dev/null"], check=True, env={**os.environ, "APPTAINER_TMPDIR": os.getcwd() + "/tmp", "TMPDIR": os.getcwd() + "/tmp"})
        num = lambda n: n.replace("node.", ""); push = {num(z.nd[i]): z.w[i] * (x[i] - ex[i]) * z.ln[i] for i in E}; n = collections.Counter(); hit = collections.defaultdict(collections.Counter); tot = collections.Counter(); W = collections.Counter(); al, sam = {}, {}
        for l in open(f + ".gaf"):
            y = l.split("\t", 6); k = (y[0], y[2], y[3]); n[k] += 1
            for m in push.keys() & set(re.findall(r"[<>]([^<>]+)", y[5])): hit[k][m] += 1
        for k, y in hit.items():
            for m, u in y.items(): tot[m] += u / n[k]
        for k, y in hit.items(): W[k[0] if k[0] in R else next(k[0] + e for e in ("/1", "/2") if k[0] + e in R)] += sum(push[m] * u / n[k] / tot[m] for m, u in y.items())   # weight of a read: its share of the coverage of each node x the push of the node
        cf = og.cram(q)   # none for one person: then we do not know the place of the reads
        for l in subprocess.run(["samtools", "view", "-F", "0x900", "--input-fmt-option", "required_fields=0x5ff", cf, f"{c}:{max(1, x0 - 1000)}-{x1 + 1000}"], capture_output=True, text=True, check=True).stdout.splitlines() if cf else (): b = l.split("\t"); fl = int(b[1]); al[b[0] + ("/1" if fl & 64 else "/2")] = (int(b[3]), b[10][::-1] if fl & 16 else b[10])
        for l in open(f + ".sam"):
            if l[0] != "@":
                y = l.split("\t", 10); fl = int(y[1])
                if not fl & 0x904: sam[y[0] + ("/1" if fl & 64 else "/2" if fl & 128 else "")] = (fl, y[5], y[9])
        [os.remove(f + e) for e in (".fa", ".sam", ".gaf")]; end = lambda k: k in al and (al[k][0] <= x0 or al[k][0] + 149 > x1); u, m = np.unique(mers("N".join(R.values())), return_counts=True)
        def share(s): h = mers(s); b = np.frombuffer(s.encode(), np.uint8); ok = np.max([np.convolve(b == j, np.ones(K, int), "valid") for j in b"ACGT"], 0) < 13 if len(h) else h > 0; c = sum(np.where(u[j] == w, m[j], 0) for w in (h, mers(og.rc(s))[::-1]) for j in [np.minimum(np.searchsorted(u, w), len(u) - 1)]); return np.array([ok.sum(), (ok & (c >= 3)).sum()]) if len(h) else np.zeros(2, int)   # 21-mers that are not nearly one base, those in two or more other reads
        S = np.zeros(12, int)   # reads that do not cross an end, clipped by 10 or more bases, then clipped part: bases, low quality, 21-mers, in other reads. Aligned part: the same four. Run of 8 or more bases within 15 bases of the clip, in the middle of the read
        for k in W:
            if end(k): continue
            S[0] += 1; y = sam.get(k) or sam.get(k[:-2]); C_ = re.findall(r"(\d+)([MIDS])", y[1]) if y else []; e = [int(C_[i][0]) if C_[i][1] == "S" else 0 for i in (0, -1)] if C_ else [0, 0]
            if sum(e) < 10: continue
            s_ = y[2]; L = len(s_); Q_ = al[k][1] if k in al and len(al[k][1]) == L else ""; Q_ = Q_[::-1] if y[0] & 16 else Q_; lo = lambda b: sum(h < "5" for h in b); mid = (e[0] + L - e[1]) // 2; S[1] += 1; S[10] += any(run8(s_[max(0, j - 15):j + 15]) for j, w in ((e[0], e[0]), (L - e[1], e[1])) if w >= 10); S[11] += run8(s_[max(e[0], mid - 15):min(L - e[1], mid + 15)]); S[6] += (L - sum(e)) * (Q_ != ""); S[7] += lo(Q_[e[0]:L - e[1]]); S[8:10] += share(s_[e[0]:L - e[1]])
            for i, j in ((0, e[0]), (L - e[1], L)):
                if j - i >= 10: S[2] += (j - i) * (Q_ != ""); S[3] += lo(Q_[i:j]); S[4:6] += share(s_[i:j])
        out.append((t, p, r, q, sum(w for k, w in W.items() if end(k)) / sum(W.values()) if cf else -1, sum(map(end, R)) / len(R), S))
    return out
def equal(a):   # one test, program and region
    t, p, r = a; z = CaseG(t, p, r); h = maggraph.hashes(z); PS = h[:, None] + h[None]; up = np.triu(np.ones(PS.shape, bool)); c = collections.Counter()
    for v in z.P.values():
        if None in v["cl"]: continue
        i, j = v["cl"]; A, B = (np.array([z.g1(k, n) for k in range(len(h))]).astype(int) for n in v["tr"]); n = np.maximum(A[:, None] + B[None], B[:, None] + A[None])[(PS == PS[i, j]) & up]; c["wrong" if v["bad"] else "right"] += 1; c["wrong, a right pair has the same score" if v["bad"] else "right, a wrong pair has the same score"] += bool((n >= v["target"]).any() if v["bad"] else (n < v["target"]).any())
    return p, c
if __name__ == "__main__":
    J = int(sys.argv[1]); DO = sys.argv[2:] or ["others", "refs", "short", "equal", "ends"]; T = collections.defaultdict(list); log("people with missing reads on a SYNG magnet", len(MISS), "parts", DO)
    if "others" in DO: [others(p) for p in PROG]
    if "refs" in DO: [refs(p) for p in PROG]
    for t, _, r in WR:
        if smag(t, r): T[t, r.split("_")[0]].append(r)
    with ProcessPoolExecutor(J) as e:
        O = [x for i, y in enumerate(e.map(short, [(*k, v) for k, v in T.items()])) if log("SYNG part", i + 1, "of", len(T)) is None for x in y] if "short" in DO else []
        for t in (*SIX, "all") if O else ():
            v = [x for x in O if t in (x[0], "all") and x[3]]; m = lambda k: [x[k][0] / x[k][1] for x in v if x[k][1]]; md = lambda k: f"{st.median(m(k)):.3f} ({len(m(k))})" if m(k) else "none"
            print("SYNG", t, "people x magnets with missing reads", sum(x[2] for x in v), "magnets", len(v), "short syncmers", sum(x[3] for x in v), "| reads over expected, median of the magnets (number of magnets): short syncmers, wrong people", md(4), "right people", md(5), "of these under 0.5", sum(x < .5 for x in m(5)), "over 0.8", sum(x > .8 for x in m(5)), "| other syncmers that the true pair has more often, wrong people", md(6), "right people", md(7))
        A = sorted({(t, p, r) for t in SIX for p in PROG[1:4] for _, r in allrows()[0][t][p]}) if "equal" in DO else []; C = collections.defaultdict(collections.Counter)
        for i, (p, c) in enumerate(e.map(equal, A, chunksize=8)): C[p].update(c); i % 500 == 499 and log("graphs", i + 1, "of", len(A))
        for p in PROG[1:4] if A else (): print(p, "right calls", C[p]["right"], "with a wrong pair at the same score", C[p]["right, a wrong pair has the same score"], "| wrong calls", C[p]["wrong"], "with a right pair at the same score", C[p]["wrong, a right pair has the same score"])
    if "ends" in DO:
        H = collections.Counter((x["test"], x["program"], x["region"], x["person"], x["class"]) for x in csv.DictReader(open(D0 + "why-magnets/hap.classes.tsv"), delimiter="\t") if x["program"] in ("FastGA", "wfmash") and x["test"].startswith("cmrg") and x["class"].startswith("extra reads")); N = collections.defaultdict(set); [N[k[:3]].add(k[3]) for k in H]; os.makedirs("tmp", exist_ok=True); lim = int(os.environ.get("LIM", 10 ** 6))
        A = sorted([(*k, sorted(v)[i:i + 3]) for k, v in N.items() for i in range(0, len(v), 3)], key=lambda a: int(a[2].split("_")[1]) - int(a[2].split("_")[2]))[-lim:]; X = {}
        with ProcessPoolExecutor(J) as e:
            for i, y in enumerate(e.map(ends, A)): X.update({k[:4]: k[4:] for k in y}); i % 20 == 19 and log("region ends", i + 1, "of", len(A))
        pc = lambda S, i, j: f"{100 * S[i] / max(1, S[j]):.0f}%"
        for p in ("FastGA", "wfmash"):
            h = [(k, n, X[k[:4]]) for k, n in H.items() if k[1] == p and k[:4] in X]; no = sum(n for _, n, y in h if y[0] is None); h = [y for y in h if y[2][0] is not None]; nc = sum(n for _, n, y in h if y[0] < 0); c = [y for y in h if y[2][0] > .5]; lg = lambda v: sum(n for k, n, _ in v if "twice" in k[4]); err = [y for y in h if 0 <= y[2][0] <= .5 and (lambda S: S[1] >= 3 and S[1] >= .5 * S[0] and S[4] and S[5] < .2 * S[4] and S[3] > .3 * S[2])(y[2][2])]; S = sum({k[:4]: y[2] for k, _, y in err}.values(), np.zeros(12, int))
            print(p, "CMRG tests, haplotypes where extra reads decide", sum(n for _, n, _ in h) + no, "| most of the extra reads cross an end of the region or lie outside of it", sum(n for _, n, _ in c), f"(median share {st.median(y[2][0] for y in c):.2f}, all recruited reads {st.median(y[2][1] for y in c):.3f}), on magnets over twice the median length", lg(c), "of", lg(h), "| half or more of the extra reads are clipped and the clipped part is errors", sum(n for _, n, _ in err), "in sample-regions", len({k[:4] for k, _, _ in err}), "reads", S[1], "bases with a quality under 20", pc(S, 3, 2), "(aligned part", pc(S, 7, 6) + ") 21-mers in two or more other reads", pc(S, 5, 4), "(aligned part", pc(S, 9, 8) + ") run of 8 or more bases at the clip", pc(S, 10, 1), "(middle of the read", pc(S, 11, 1) + ") | other", sum(n for _, n, _ in h) - sum(n for _, n, _ in c) - sum(n for _, n, _ in err) + no, "of these no extra node", no, "no CRAM file of the person", nc)
    log("done")
