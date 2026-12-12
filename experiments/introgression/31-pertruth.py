#!/usr/bin/env python3
"""Per-assembly S. paradoxus truth from markers, independent of the caller.
Marker: a DBVPG6765#0 position where the primary DBVPG6765#0 -> CBS432#0 record (mapq >= 5) has a base mismatch (D'Angiolo 2020 definition,
with minimap2 asm20 in place of nucmer). At each marker, each Alpechin haplotype has state P (CBS432 base), C (DBVPG6765 base), O (other)
or N (no primary record with mapq >= 5). Run rule (D'Angiolo 2020, Methods p. 19): blocks of P markers, P runs joined across fewer than
10 C markers, kept with at least 10 P markers. Coordinates: DBVPG6765#0 and, through the first and last P marker, the haplotype.
Strict markers (MODE strict): positions where all 11 S. paradoxus haplotypes of the panel have the same base and DBVPG6765#0, S288C#0
and CPI_1c#0 (every non-Alpechin S. cerevisiae of the panel) each have another base; P is then that S. paradoxus base.
Usage: 31-pertruth.py OUT_DIR TABLE3 CARRIERS KEPT_BEST KEPT_W500 CTL_FAI [dangiolo|strict]  (writes OUT_DIR/*.tsv, log on stderr)"""
import csv, re, sys, time
from array import array
from collections import defaultdict, Counter
O, T3, CAR, KB, KW, FAI = sys.argv[1:7]
MODE = sys.argv[7] if len(sys.argv) > 7 else "dangiolo"
SPH = ["CBS432", "LL2011_012", "LL2012_001", "LL2012_016", "MSH604", "N44", "R23", "UFRJ50816", "UWOPS919171", "WX20", "YPS138"]
SCO = ["S288C", "CPI_1c"]
HAPS = ["AHL", "AIE", "AVB", "CPG_1a"]; DNAME = dict(zip(HAPS, ["AHL", "AIE", "AVB", "CPG"]))
MINQ, MINRUN, MAXGAP, MAXDIST, END = 5, 10, 10, 5000, 30000
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
comp = bytes.maketrans(b"ACGTN", b"TGCAN")
log("parameters: mapq >= %d, run >= %d S. paradoxus markers, joined across < %d S. cerevisiae markers, split where consecutive markers are > %d bp apart in the haplotype, end zone %d bp" % (MINQ, MINRUN, MAXGAP, MAXDIST, END))
seq, name = {}, None
for line in open(O + "/DBVPG6765.fa"):
    if line[0] == ">":
        name = line[1:].split()[0]; seq[name] = bytearray()
    else:
        seq[name] += line.strip().upper().encode()
log("DBVPG6765#0: %d contigs, %d bp" % (len(seq), sum(map(len, seq.values()))))
flen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}

def load(h):
    """per DBVPG contig: target base (0 = none), target contig id, target position; longest record wins"""
    base = {c: bytearray(len(s)) for c, s in seq.items()}
    tid = {c: array("i", [-1]) * len(s) for c, s in seq.items()}
    tpos = {c: array("i", [-1]) * len(s) for c, s in seq.items()}
    tnames, recs, low = [], [], 0
    for line in open("%s/%s.paf" % (O, h)):
        f = line.rstrip("\n").split("\t")
        if "tp:A:P" not in f[12:]:
            continue
        if int(f[11]) < MINQ:
            low += 1; continue
        recs.append(f)
    recs.sort(key=lambda f: int(f[3]) - int(f[2]))
    for f in recs:
        q, qs, qe, st, t, ts, te = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
        if t not in tnames:
            tnames.append(t)
        ti = tnames.index(t)
        cs = [x[5:] for x in f[12:] if x.startswith("cs:Z:")][0]
        qp, tp = (qs if st == "+" else qe - 1), ts  # cs runs along the target forward strand
        dq = 1 if st == "+" else -1
        for op, val in re.findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
            if op == ":":
                for _ in range(int(val)):
                    base[q][qp] = seq[q][qp]; tid[q][qp] = ti; tpos[q][qp] = tp; qp += dq; tp += 1
            elif op == "*":
                b = val[0].upper().encode()
                base[q][qp] = b[0] if st == "+" else b.translate(comp)[0]; tid[q][qp] = ti; tpos[q][qp] = tp; qp += dq; tp += 1
            elif op == "+":
                for _ in range(len(val)):
                    base[q][qp] = 0; tid[q][qp] = -1; qp += dq
            elif op == "-":
                tp += len(val)
    log("%s: %d primary records with mapq >= %d used, %d primary below" % (h, len(recs), MINQ, low))
    return base, tid, tpos, tnames

ACGT = set(b"ACGT")
log("marker mode %s" % MODE)
if MODE == "dangiolo":
    cb = load("CBS432")[0]
    markers = {c: [p for p in range(len(s)) if s[p] in ACGT and cb[c][p] in ACGT and cb[c][p] != s[p]] for c, s in seq.items()}
else:
    spb = [load(h)[0] for h in SPH]
    scb = [load(h)[0] for h in SCO]
    cb, markers = {}, {}
    for c, s in seq.items():
        cb[c] = bytearray(len(s)); mk = []
        for p in range(len(s)):
            b = spb[0][c][p]
            if b not in ACGT or s[p] == b or any(x[c][p] != b for x in spb[1:]):
                continue
            if all(x[c][p] in ACGT and x[c][p] != b for x in scb):
                cb[c][p] = b; mk.append(p)
        markers[c] = mk
log("markers: %d on %d bp of DBVPG6765#0 aligned to CBS432#0" % (sum(map(len, markers.values())), sum(sum(1 for b in cb[c] if b) for c in cb)))

t3 = list(csv.DictReader(open(T3), delimiter="\t"))
segiv = defaultdict(list)
for r in t3:
    segiv["DBVPG6765#0#chr" + r["chrom"]].append((int(r["DBVPG6765_start"]), int(r["DBVPG6765_end"]), r["id"]))
def seg_of(c, p):
    for a, b, i in segiv[c]:
        if a <= p < b:
            return i
    return None
state, blocks = {}, {}
for h in HAPS:
    base, tid, tpos, tnames = load(h)
    st = {}
    n = Counter()
    for c, mk in markers.items():
        s = bytearray()
        for p in mk:
            b = base[c][p]
            x = b"N" if b == 0 else b"P" if b == cb[c][p] else b"C" if b == seq[c][p] else b"O"
            s += x; n[x] += 1
        st[c] = s
    state[h] = st
    log("%s: marker states %s" % (h, dict((k.decode(), v) for k, v in n.items())))
    # runs along the haplotype: markers ordered by their position in the haplotype (rearrangement-safe)
    pts = []
    for c, mk in markers.items():
        s = st[c]
        for i, p in enumerate(mk):
            if s[i] in b"PC" and tid[c][p] >= 0:
                pts.append((tnames[tid[c][p]], tpos[c][p], s[i] == ord("P"), c, p))
    pts.sort()
    bl = []
    def close(run):
        while run and not run[-1][2]:
            run = run[:-1]
        ps = [x for x in run if x[2]]
        if len(ps) >= MINRUN:
            dc = Counter(x[3] for x in ps).most_common(1)[0][0]
            dp = [x[4] for x in ps if x[3] == dc]
            segs = sorted(set(seg_of(x[3], x[4]) for x in ps) - {None})
            bl.append((dc, min(dp), max(dp) + 1, len(ps), len(run) - len(ps), ps[0][0], ps[0][1], ps[-1][1] + 1, len(set(x[3] for x in ps)), ",".join(segs) or "-"))
    run, cgap, prev = [], 0, None
    for x in pts:
        if prev is not None and (x[0] != prev[0] or x[1] - prev[1] > MAXDIST):
            close(run); run, cgap = [], 0
        prev = x
        if x[2]:
            run.append(x); cgap = 0
        elif run:
            cgap += 1
            if cgap >= MAXGAP:
                close(run); run, cgap = [], 0
            else:
                run.append(x)
    close(run)
    blocks[h] = bl
    log("%s: %d S. paradoxus runs, %d bp in DBVPG6765#0 coordinates" % (h, len(bl), sum(b[2] - b[1] for b in bl)))
with open(O + "/runs.tsv", "w") as w:
    w.write("haplotype\tdbvpg_contig\tdbvpg_start\tdbvpg_end\tsp_markers\tsc_markers_inside\thap_contig\thap_start\thap_end\tdbvpg_contigs\tsegments\n")
    for h in HAPS:
        for b in blocks[h]:
            w.write("%s\t%s\n" % (h, "\t".join(map(str, b))))

# 1-2. per segment and haplotype: present sub-intervals, marker counts, against the D'Angiolo carriers
car = {r["id"]: r["strains"] for r in csv.DictReader(open(CAR), delimiter="\t")}
carriers = lambda i: set(DNAME.values()) if car[i] == "ALL" else set(car[i].split(";"))
cls = Counter(); ex = {}
segpresent = defaultdict(list)  # (h) -> list of (hap contig, start, end, id) of the present part
with open(O + "/segments.tsv", "w") as w:
    w.write("id\tlength\tdangiolo_carriers\thaplotype\tcarrier\tsp\tsc\tother\tna\tpresent_dbvpg\tpresent_bp\tclass\n")
    for r in t3:
        c = "DBVPG6765#0#chr" + r["chrom"]; s, e = int(r["DBVPG6765_start"]), int(r["DBVPG6765_end"])
        mk = markers[c]
        for h in HAPS:
            idx = [i for i, p in enumerate(mk) if s <= p < e]
            n = Counter(chr(state[h][c][i]) for i in idx)
            pres = [(max(s, b[1]), min(e, b[2]), b) for b in blocks[h] if r["id"] in b[9].split(",") and b[0] == c]
            pbp = sum(x[1] - x[0] for x in pres)
            isc = DNAME[h] in carriers(r["id"])
            k = ("carrier" if isc else "non-carrier") + (", present" if pres else ", absent")
            cls[k] += 1; ex.setdefault(k, "%s %s (%s bp, carriers %s): %d S. paradoxus, %d S. cerevisiae markers, present %d bp" % (r["id"], h, r["length"], car[r["id"]], n["P"], n["C"], pbp))
            for a, b_, bb in pres:
                segpresent[h].append((r["id"], bb))
            w.write("\t".join(map(str, [r["id"], r["length"], car[r["id"]], h, int(isc), n["P"], n["C"], n["O"], n["N"],
                    ";".join("%d-%d" % (a, b_) for a, b_, _ in pres) or "-", pbp, k])) + "\n")
for k in sorted(cls):
    log("segment x haplotype: %s %d, example %s" % (k, cls[k], ex[k]))

# 3-4. callers against the per-assembly runs, in haplotype coordinates
def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out
def ovl(a, b):  # bp of a (merged list) covered by b (merged list)
    n = 0; j = 0
    for x, y in a:
        for u, v in b:
            n += max(0, min(y, v) - max(x, u))
    return n
in114 = {h: set(id(b) for b in blocks[h] if b[9] != "-") for h in HAPS}
with open(O + "/score.tsv", "w") as w:
    w.write("caller\thaplotype\ttruth\truns\truns_found\truns_bp\trecall_bp\tcall_bp\tcalls_outside_runs_bp\toutside_end_bp\n")
    for cname, kf in (("best_bp", KB), ("w500", KW)):
        calls = defaultdict(list)
        for l in open(kf):
            f = l.rstrip("\n").split("\t")
            if f[3] == "Sp" and f[0].split("#")[0] in HAPS:
                calls[f[0].split("#")[0]].append((f[0], int(f[1]), int(f[2])))
        for h in HAPS:
            cc = defaultdict(list)
            for c, a, b in calls[h]:
                cc[c].append((a, b))
            cc = {c: merge(v) for c, v in cc.items()}
            for tname, sel in (("in114", lambda b: id(b) in in114[h]), ("notin114", lambda b: id(b) not in in114[h]), ("all", lambda b: True)):
                runs = [b for b in blocks[h] if sel(b)]
                rr = defaultdict(list)
                for b in runs:
                    rr[b[5]].append((b[6], b[7]))
                rr = {c: merge(v) for c, v in rr.items()}
                found = sum(1 for b in runs if any(a < b[7] and e > b[6] for a, e in cc.get(b[5], [])))
                rbp = sum(b - a for v in rr.values() for a, b in v)
                rec = sum(ovl(rr[c], cc.get(c, [])) for c in rr)
                allr = defaultdict(list)
                for b in blocks[h]:
                    allr[b[5]].append((b[6], b[7]))
                allr = {c: merge(v) for c, v in allr.items()}
                cbp = sum(b - a for v in cc.values() for a, b in v)
                inside = sum(ovl(v, allr.get(c, [])) for c, v in cc.items())
                endz = lambda c: [(0, END), (flen[c] - END, flen[c])]
                outs_end = sum(ovl(v, endz(c)) - ovl(merge([(max(a, u), min(b, x)) for a, b in v for u, x in endz(c) if min(b, x) > max(a, u)]), allr.get(c, [])) for c, v in cc.items())
                w.write("\t".join(map(str, [cname, h, tname, len(runs), found, rbp, "%.4f" % (rec / rbp if rbp else 0), cbp, cbp - inside, outs_end])) + "\n")
log("wrote runs.tsv, segments.tsv, score.tsv")
