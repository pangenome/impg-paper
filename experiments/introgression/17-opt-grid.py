#!/usr/bin/env python3
"""Score every caller configuration of the grid on one panel and one impg untangle configuration.
The window rule is the one of experiments/yeast235/introgression_call.py (with its options --metric, --sc-ref, --min-donor,
--exclude-clade), recomputed with numpy for every configuration; --dump writes the kept segments of one configuration so that we can
compare them with the caller's own output (18-opt-verify.sh).
Usage: 17-opt-grid.py --panel ctl|ais|end|y12 --untangle DIR --untangle-name NAME --species TSV --fai FAI --clades TSV
       --projection recall.projection.tsv --ais ais_expected.tsv --endcalls endcalls.tsv --out TSV [--dump MODE,METRIC,SCREF,MIND,MARGIN,BRIDGE,MINLEN]
Grid: mode all|clade, metric jaccard|identity, sc-ref best|median|k2|k5|k10, min-donor none|jaccard:0.9|0.95|0.98|identity:0.9|0.95|0.98,
margin 0.02|0.05|0.1|0.2, bridge 0|2000|5000|10000, minimum segment 1000|2000|3000|5000|10000 (11,200 configurations).
Scores (bp of kept segment spans, start to end, as 11-ctl-recall.py):
  Alpechin queries: a D'Angiolo 2020 segment is found when a kept S. paradoxus segment overlaps its projection on the query;
  tune = AHL#0 + AIE#0, hold = AVB#0 + CPG_1a#0, all4 = the four, a segment counts once if found in any haplotype of the set; bp recall = sum over
  segments of the larger overlap / sum of the larger projection; false bp = kept bp that is not S. paradoxus inside a projection,
  split into end (within 30 kb of a contig end) and interior.
  AIS: recall = S. kudriavzevii bp inside ais_expected.tsv / expected bp; false = every other kept bp.
  End calls: kept bp overlapping the three regions of endcalls.tsv; other = kept bp elsewhere on those queries."""
import argparse, collections, csv, itertools, statistics, sys, time
import numpy as np

END = 30000
GRID = dict(mode=["all", "clade"], metric=["jaccard", "identity"], scref=["best", "median", "k2", "k5", "k10"],
            mind=["none", "jaccard:0.9", "jaccard:0.95", "jaccard:0.98", "identity:0.9", "identity:0.95", "identity:0.98"],
            margin=[0.02, 0.05, 0.1, 0.2], bridge=[0, 2000, 5000, 10000], minlen=[1000, 2000, 3000, 5000, 10000])
TUNE, HOLD = ["AHL#0", "AIE#0"], ["AVB#0", "CPG_1a#0"]


def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr, flush=True)


def hap(n):
    return "#".join(n.split("#")[:2])


def code(sp):
    g, s = sp.split()[:2]
    return g[0] + s[0] if s[0] in "ckp" else g[0] + s[:3]


class Cov:
    """bp of a set of disjoint sorted intervals lying in [0, x), vectorized over x."""
    def __init__(self, iv, disjoint=False):
        iv = iv if disjoint else merge(iv)
        self.s = np.array([a for a, b in iv], dtype=np.int64)
        self.e = np.array([b for a, b in iv], dtype=np.int64)
        self.c = np.concatenate([[0], np.cumsum(self.e - self.s)])

    def __call__(self, x):
        x = np.asarray(x, dtype=np.int64)
        if len(self.s) == 0:
            return np.zeros_like(x)
        i = np.searchsorted(self.s, x, side="right") - 1
        ic = np.clip(i, 0, None)
        part = np.clip(np.minimum(x, self.e[ic]) - self.s[ic], 0, None)
        return np.where(i < 0, 0, self.c[ic] + part)


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def load_query(path, q, haps, species, excluded):
    """Windows x target haplotypes: Jaccard, identity, name rank of each haplotype's best interval; per mode the allowed haplotypes."""
    best = collections.defaultdict(dict)  # (contig, start, end) -> hap -> (jac, idn, name)
    rows = 0
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        rows += 1
        h = hap(f[3])
        if h == q:
            continue
        jac = float(f[6])
        d = best[f[0], int(f[1]), int(f[2])]
        if h not in d or jac > d[h][0]:  # first row of the haplotype in file (rank) order among equal printed scores, as introgression_call.py
            d[h] = (jac, float(f[10]), f[3], (-jac, f[3], int(f[4]), int(f[5]), f[7]), f[9])
    keys = sorted(best)
    names = sorted({v[2] for d in best.values() for v in d.values()})
    nr = {n: i for i, n in enumerate(names)}
    hi = {h: i for i, h in enumerate(haps)}
    nW, nH = len(keys), len(haps)
    J = np.full((nW, nH), -1.0)
    I = np.zeros((nW, nH))
    K = np.full((nW, nH), np.iinfo(np.int64).min, dtype=np.int64)  # ranking key: Jaccard desc, then target name asc
    r1 = np.full(nW, -1)
    for w, k in enumerate(keys):
        for h, v in best[k].items():
            j = hi[h]
            J[w, j], I[w, j] = v[0], v[1]
            K[w, j] = int(round(v[0] * 1e6)) * 100000 - nr[v[2]]
            if v[4] == "1":
                r1[w] = j
    contigs = sorted({k[0] for k in keys})
    ci = {c: i for i, c in enumerate(contigs)}
    win = dict(cid=np.array([ci[k[0]] for k in keys]), st=np.array([k[1] for k in keys], dtype=np.int64),
               en=np.array([k[2] for k in keys], dtype=np.int64), contigs=contigs, J=J, I=I, K=K, R1=r1, rows=rows)
    # the BEDPE rank-1 haplotype is used when allowed; check it has the best printed score, and count windows where the recomputed
    # order (printed score, then name) differs (impg ranks by the unrounded score)
    allow = np.array([h != q for h in haps])
    rk = np.where(allow[None, :] & (J >= 0), K, np.iinfo(np.int64).min).argmax(1)
    has_r1 = np.flatnonzero(r1 >= 0)
    if (J[has_r1, r1[has_r1]] != J[has_r1, rk[has_r1]]).any():
        raise SystemExit("%s: a BEDPE rank-1 row scores below another row" % path)
    log("%s: %d BEDPE rows, %d windows, %d with a rank-1 row on another haplotype; %d windows where impg breaks a printed-score tie "
        "differently from the target name" % (path, rows, nW, len(has_r1), int((rk[has_r1] != r1[has_r1]).sum())))
    return win


def window_inputs(win, q, haps, species, excl, sc_haps):
    """Per (mode, metric, sc-ref): rank-1 species, rank-1 value, rank-1 Jaccard and identity, S. cerevisiae reference and best, best donor."""
    out = {}
    sp = np.array([species[h] for h in haps])
    for mode in GRID["mode"]:
        allow = np.array([h != q and (mode == "all" or h not in excl) for h in haps])
        present = allow[None, :] & (win["J"] >= 0)
        keep = present.any(1)
        Kx = np.where(present, win["K"], np.iinfo(np.int64).min)
        idx = np.arange(len(Kx))
        b1 = win["R1"]
        r1 = np.where((b1 >= 0) & allow[np.clip(b1, 0, None)], b1, Kx.argmax(1))
        sct = [i for i, h in enumerate(haps) if allow[i] and species[h] == "Sc" and h in sc_haps]
        for metric in GRID["metric"]:
            V = np.where(present, win["J"] if metric == "jaccard" else win["I"], 0.0)
            sc_best = np.where(present[:, sp == "Sc"], V[:, sp == "Sc"], 0.0).max(1) if (sp == "Sc").any() else np.zeros(len(r1))
            dmask = (sp != "Sc")
            other = V[:, dmask].max(1) if dmask.any() else np.zeros(len(r1))
            Vs = np.sort(V[:, sct], axis=1)[:, ::-1] if sct else np.zeros((len(r1), 0))
            for scref in GRID["scref"]:
                if scref == "best":
                    ref = sc_best
                elif scref == "median":
                    ref = np.median(Vs, axis=1) if Vs.shape[1] else np.zeros(len(r1))
                else:
                    k = int(scref[1:])
                    ref = Vs[:, k - 1] if Vs.shape[1] >= k else np.zeros(len(r1))
                out[mode, metric, scref] = dict(keep=keep, r1sp=sp[r1], r1val=V[idx, r1], r1jac=win["J"][idx, r1], r1idn=win["I"][idx, r1],
                                                ref=ref, sc_best=sc_best, other=other)
    return out


def segments(cid, st, en, cls, bridge):
    """Kept-window classes -> segments (start index, end index into the donor window list), as introgression_call.py segments()."""
    D = np.flatnonzero(cls > 0)
    if len(D) == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    scum = np.concatenate([[0], np.cumsum(cls == 0)])
    a, b = D[:-1], D[1:]
    join = (cid[a] == cid[b]) & (cls[a] == cls[b]) & (scum[b] - scum[a + 1] == 0) & (st[b] - en[a] <= bridge)
    first = np.concatenate([[True], ~join])
    starts = np.flatnonzero(first)
    ends = np.concatenate([starts[1:] - 1, [len(D) - 1]])
    return cid[D[starts]], st[D[starts]], en[D[ends]], cls[D[starts]]


def main():
    ap = argparse.ArgumentParser()
    for a in ("panel", "untangle", "untangle_name", "species", "fai", "clades", "projection", "ais", "endcalls", "out"):
        ap.add_argument("--" + a.replace("_", "-"), required=True)
    ap.add_argument("--dump", default=None)
    ap.add_argument("--queries", default=None, help="comma-separated query haplotypes (default: by panel)")
    ap.add_argument("--mask", default=None, help="BED: score only windows lying inside these intervals (targeted alignments)")
    ap.add_argument("--runs", default=None, help="31-pertruth.py runs.tsv: also score the Alpechin queries against these marker runs")
    ap.add_argument("--minlens", default=None, help="comma-separated minimum segment lengths (default: %s)" % GRID["minlen"])
    ap.add_argument("--margins", default=None, help="comma-separated margins (default: %s)" % GRID["margin"])
    o = ap.parse_args()
    log("start: %s" % vars(o))
    if o.minlens:
        GRID["minlen"] = [int(x) for x in o.minlens.split(",")]
    if o.margins:
        GRID["margin"] = [float(x) for x in o.margins.split(",")]
    runs = collections.defaultdict(list)  # query -> (hap contig, start, end)
    if o.runs:
        for r in csv.DictReader(open(o.runs), delimiter="\t"):
            runs[r["haplotype"] + "#0"].append((r["hap_contig"], int(r["hap_start"]), int(r["hap_end"])))
        log("runs %s: %s" % (o.runs, ", ".join("%s %d" % (q, len(v)) for q, v in sorted(runs.items()))))
    species = {}
    for l in open(o.species):
        h, s = l.rstrip("\n").split("\t")
        species[h] = code(s)
    donors = sorted(set(species.values()) - {"Sc"})
    dcode = {d: i + 1 for i, d in enumerate(donors)}
    haps = sorted(species)
    sc_haps = {h for h in haps if species[h] == "Sc"}
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(o.fai)}
    clade = dict(l.rstrip("\n").split("\t") for l in open(o.clades))
    queries = o.queries.split(",") if o.queries else {"ctl": sorted(sc_haps), "y12": sorted(sc_haps), "ais": ["AIS#1", "AIS#2"], "end": ["CIH#1", "ABA#0"]}[o.panel]
    mask = None
    if o.mask:
        mask = collections.defaultdict(list)
        for l in open(o.mask):
            c, a, b = l.split("\t")[:3]
            mask[c].append((int(a), int(b)))
        log("mask %s: %d intervals, %d bp" % (o.mask, sum(len(v) for v in mask.values()), sum(b - a for v in mask.values() for a, b in v)))
    # truth per query: list of (contig, start, end, correct donor code, segment id)
    proj = [l.rstrip("\n").split("\t") for l in open(o.projection)]
    ph = proj[0]
    segs_t3 = [dict(zip(ph, r)) for r in proj[1:]]
    truth = collections.defaultdict(list)
    for s in segs_t3:
        for q in TUNE + HOLD:
            truth[q].append((s[q + "_contig"], int(s[q + "_start"]), int(s[q + "_end"]), dcode["Sp"], s["id"]))
    for l in list(open(o.ais))[1:]:
        c, a, b, d = l.split("\t")[:4]
        truth[hap(c)].append((c, int(a), int(b), dcode[d], c))
    endr = collections.defaultdict(list)
    for l in list(open(o.endcalls))[1:]:
        c, a, b, n = l.rstrip("\n").split("\t")
        endr[hap(c)].append((c, int(a), int(b), n))
    seg_ids = [s["id"] for s in segs_t3]
    seg_len = np.array([int(s["length"]) for s in segs_t3])
    seg_bin = np.array([s["bin"] for s in segs_t3])
    seg_pos = np.array([s["position"] for s in segs_t3])
    # per query: windows and per-contig coverage helpers
    Q = {}
    for q in queries:
        st_ = clade.get(q.split("#")[0])
        if st_ is None:
            raise SystemExit("no clade for %s" % q)
        excl = {h for h in haps if h != q and (h.split("#")[0] == q.split("#")[0] or (st_ != "NA" and clade.get(h.split("#")[0]) == st_))}
        win = load_query("%s/%s.bedpe" % (o.untangle, q.replace("#", "-")), q, haps, species, excl)
        if mask is not None:
            inside = np.zeros(len(win["st"]), dtype=bool)
            for i, c in enumerate(win["contigs"]):
                m = win["cid"] == i
                for a, b in mask.get(c, []):
                    inside[m] |= (win["st"][m] >= a) & (win["en"][m] <= b)
            for k in ("cid", "st", "en", "J", "I", "K", "R1"):
                win[k] = win[k][inside]
            log("%s: %d of %d windows inside the mask" % (q, int(inside.sum()), len(inside)))
        log("%s: clade %s, excluded in mode clade: %s" % (q, st_, " ".join(sorted(excl)) or "none"))
        inp = window_inputs(win, q, haps, species, excl, sc_haps)
        cs = win["contigs"]
        tv = {c: [(a, b) for cc, a, b, d, i in truth[q] if cc == c] for c in cs}
        zone = {c: [(0, min(END, lens[c])), (max(0, lens[c] - END), lens[c])] for c in cs}
        tz = {c: [(max(a, za), min(b, zb)) for a, b in merge(tv[c]) for za, zb in merge(zone[c]) if min(b, zb) > max(a, za)] for c in cs}
        er = {c: [(a, b) for cc, a, b, n in endr[q] if cc == c] for c in cs}
        Q[q] = dict(win=win, inp=inp, cov_t=[Cov(tv[c]) for c in cs], cov_z=[Cov(zone[c]) for c in cs], cov_tz=[Cov(tz[c]) for c in cs],
                    cov_e=[Cov(er[c]) for c in cs], tdon={c: (truth[q][0][3] if truth[q] else 0) for c in cs},
                    tbp=sum(b - a for c, a, b, d, i in truth[q]))
        pc = np.array([cs.index(c) if c in cs else -1 for c, a, b, d, i in truth[q]], dtype=np.int64)
        Q[q]["pc"], Q[q]["pa"], Q[q]["pb"] = pc, np.array([t[1] for t in truth[q]], dtype=np.int64), np.array([t[2] for t in truth[q]], dtype=np.int64)
        if (pc < 0).any():
            log("%s: %d truth intervals on contigs without windows" % (q, int((pc < 0).sum())))
        if q in runs:
            rv = {c: [(a, b) for cc, a, b in runs[q] if cc == c] for c in cs}
            rz = {c: [(max(a, za), min(b, zb)) for a, b in merge(rv[c]) for za, zb in merge(zone[c]) if min(b, zb) > max(a, za)] for c in cs}
            rc = np.array([cs.index(c) if c in cs else -1 for c, a, b in runs[q]], dtype=np.int64)
            Q[q].update(cov_r=[Cov(rv[c]) for c in cs], cov_rz=[Cov(rz[c]) for c in cs], rc=rc,
                        ra=np.array([x[1] for x in runs[q]], dtype=np.int64), rb=np.array([x[2] for x in runs[q]], dtype=np.int64),
                        rbp=sum(b - a for v in rv.values() for a, b in merge(v)) + sum(b - a for c, a, b in runs[q] if c not in cs))
            if (rc < 0).any():
                log("%s: %d runs on contigs without windows" % (q, int((rc < 0).sum())))

    def score_query(q, cid, s, e, d):
        """Per-query scores of kept segments (contig index, start, end, donor code)."""
        z = Q[q]
        tot = int((e - s).sum())
        true_bp = 0
        fz = 0  # false bp in the end zone
        ecall = 0
        for c in np.unique(cid):
            m = cid == c
            ss, ee, dd = s[m], e[m], d[m]
            ok = dd == z["tdon"][z["win"]["contigs"][c]]
            t = z["cov_t"][c](ee) - z["cov_t"][c](ss)
            tzv = z["cov_tz"][c](ee) - z["cov_tz"][c](ss)
            zz = z["cov_z"][c](ee) - z["cov_z"][c](ss)
            true_bp += int(t[ok].sum())
            fz += int(zz.sum() - tzv[ok].sum())
            ecall += int((z["cov_e"][c](ee) - z["cov_e"][c](ss)).sum())
        r = dict(kept=tot, true=true_bp, false_end=fz, false_int=tot - true_bp - fz, endcall=ecall)
        if q in TUNE + HOLD:
            sp = d == dcode["Sp"]
            ov = np.zeros(len(z["pc"]), dtype=np.int64)
            for c in np.unique(cid[sp]):
                m = sp & (cid == c)
                cv = Cov(list(zip(s[m].tolist(), e[m].tolist())), disjoint=True)
                k = z["pc"] == c
                ov[k] = cv(z["pb"][k]) - cv(z["pa"][k])
            r["ov"], r["pl"] = ov, z["pb"] - z["pa"]
        if q in runs:
            sp = d == dcode["Sp"]
            inr, inrz, zz, rec = 0, 0, 0, 0
            found = np.zeros(len(z["rc"]), dtype=bool)
            for c in np.unique(cid):
                m = cid == c
                inr += int((z["cov_r"][c](e[m]) - z["cov_r"][c](s[m])).sum())
                inrz += int((z["cov_rz"][c](e[m]) - z["cov_rz"][c](s[m])).sum())
                zz += int((z["cov_z"][c](e[m]) - z["cov_z"][c](s[m])).sum())
                ms = m & sp
                rec += int((z["cov_r"][c](e[ms]) - z["cov_r"][c](s[ms])).sum())
                cv = Cov(list(zip(s[ms].tolist(), e[ms].tolist())), disjoint=True)
                k = z["rc"] == c
                found[k] = (cv(z["rb"][k]) - cv(z["ra"][k])) > 0
            r.update(run_found=int(found.sum()), run_rec=rec, run_out_end=zz - inrz, run_out_int=tot - inr - (zz - inrz))
        return r

    def set_scores(prefix, R, qs):
        ov = np.max([R[q]["ov"] for q in qs], axis=0)
        pl = np.max([R[q]["pl"] for q in qs], axis=0)
        f = ov > 0
        out = {prefix + "found": int(f.sum()), prefix + "bp_recall": round(float(ov.sum() / pl.sum()), 4)}
        for b in ("<2kb", "2-5kb", "5-10kb", ">=10kb"):
            out[prefix + "found_" + b] = int(f[seg_bin == b].sum())
        out[prefix + "found_interior"] = int(f[seg_pos == "Interstitial"].sum())
        out[prefix + "found_terminal"] = int(f[seg_pos == "Terminal"].sum())
        out[prefix + "false_int_bp"] = sum(R[q]["false_int"] for q in qs)
        out[prefix + "false_end_bp"] = sum(R[q]["false_end"] for q in qs)
        return out

    keys = ["untangle", "mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
    dump = o.dump.split(",") if o.dump else None
    nrow = 0
    with open(o.out, "w") as out:
        header = None
        for mode, metric, scref in itertools.product(GRID["mode"], GRID["metric"], GRID["scref"]):
            if dump and [mode, metric, scref] != dump[:3]:
                continue
            for mind, margin in itertools.product(GRID["mind"], GRID["margin"]):
                if dump and [mind, str(margin)] != dump[3:5]:
                    continue
                cls = {}
                for q in queries:
                    x = Q[q]["inp"][mode, metric, scref]
                    don = (x["r1sp"] != "Sc") & (x["r1val"] - x["ref"] >= margin)
                    if mind != "none":
                        mt, v = mind.split(":")
                        don &= (x["r1jac"] if mt == "jaccard" else x["r1idn"]) >= float(v)
                    c = np.where(don, np.array([dcode.get(t, 0) for t in x["r1sp"]]), np.where(x["sc_best"] - x["other"] >= margin, 0, -1))
                    cls[q] = np.where(x["keep"], c, -2)
                for bridge in GRID["bridge"]:
                    if dump and str(bridge) != dump[5]:
                        continue
                    segs = {}
                    for q in queries:
                        w = Q[q]["win"]
                        k = cls[q] > -2
                        segs[q] = segments(w["cid"][k], w["st"][k], w["en"][k], cls[q][k], bridge)
                    for minlen in GRID["minlen"]:
                        R = {}
                        cfg = [o.untangle_name, mode, metric, scref, mind, str(margin), str(bridge), str(minlen)]
                        for q in queries:
                            cid, s, e, d = segs[q]
                            m = e - s >= minlen
                            R[q] = score_query(q, cid[m], s[m], e[m], d[m])
                            if dump and cfg[1:] == dump:
                                for c_, s_, e_, d_ in zip(cid[m], s[m], e[m], d[m]):
                                    print("%s\t%d\t%d\t%s" % (Q[q]["win"]["contigs"][c_], s_, e_, donors[d_ - 1]))
                        row = dict(zip(keys, cfg))
                        if o.panel == "ctl":
                            row.update(set_scores("tune_", R, TUNE))
                            row.update(set_scores("hold_", R, HOLD))
                            row.update(set_scores("all4_", R, TUNE + HOLD))
                            if runs:
                                A = TUNE + HOLD
                                row["runs_found"] = sum(R[q]["run_found"] for q in A)
                                row["runs_n"] = sum(len(Q[q]["rc"]) for q in A)
                                row["runs_bp_recall"] = round(sum(R[q]["run_rec"] for q in A) / sum(Q[q]["rbp"] for q in A), 4)
                                row["runs_false_int_bp"] = sum(R[q]["run_out_int"] for q in A)
                                row["runs_false_end_bp"] = sum(R[q]["run_out_end"] for q in A)
                                for q in A:
                                    row["runs_found_" + q.split("#")[0]] = R[q]["run_found"]
                                for q in A:  # per haplotype, for cross-strain tuning
                                    h = q.split("#")[0]
                                    row.update({"runs_n_" + h: len(Q[q]["rc"]), "runs_bp_" + h: Q[q]["rbp"], "runs_rec_bp_" + h: R[q]["run_rec"],
                                                "runs_false_int_bp_" + h: R[q]["run_out_int"], "runs_false_end_bp_" + h: R[q]["run_out_end"]})
                            if "S288C#0" in R:
                                row["ctl_ref_kept_bp"] = sum(R[q]["kept"] for q in ("S288C#0", "DBVPG6765#0"))
                                row["ctl_CPI_kept_bp"] = R["CPI_1c#0"]["kept"]
                        elif o.panel in ("ais", "y12"):
                            p = o.panel + "_"
                            aq = ["AIS#1", "AIS#2"]
                            row[p + "AIS_recall"] = round(sum(R[q]["true"] for q in aq) / sum(Q[q]["tbp"] for q in aq), 4)
                            row[p + "AIS_false_int_bp"] = sum(R[q]["false_int"] for q in aq)
                            row[p + "AIS_false_end_bp"] = sum(R[q]["false_end"] for q in aq)
                        if o.panel in ("end", "y12"):
                            p = o.panel + "_"
                            eq = ["CIH#1", "ABA#0"]
                            row[p + "endcall_bp"] = sum(R[q]["endcall"] for q in eq)
                            oq = [q for q in queries if q not in ("AIS#1", "AIS#2")]
                            row[p + "other_int_bp"] = sum(R[q]["false_int"] for q in oq)
                            row[p + "other_end_bp"] = sum(R[q]["false_end"] for q in oq) - row[p + "endcall_bp"]
                        if header is None:
                            header = list(row)
                            out.write("\t".join(header) + "\n")
                        out.write("\t".join(str(row[h]) for h in header) + "\n")
                        nrow += 1
            log("%s %s %s done, %d rows" % (mode, metric, scref, nrow))
    log("end: %d configurations written to %s" % (nrow, o.out))


main()
