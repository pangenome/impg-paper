#!/usr/bin/env python3
"""Which raw records sweepga's filter drops, and at which stage, by length, identity, Ty content and chromosome pair.
Usage: records.py RAW_PAF PLANESWEEP_PAF FILTERED_PAF REPEATS_BED ALIGNER OUT_PREFIX
RAW = impg align --no-filter; PLANESWEEP = --scaffold-jump 0 (stage 1 + plane sweep, no scaffolds); FILTERED = defaults.
Stage of a dropped record: self (query name = target name, stage 1), plane_sweep (not in PLANESWEEP), scaffold (in PLANESWEEP, not in FILTERED).
Ty record: >= 50% of its query span or of its target span lies in Ty/LTR intervals of REPEATS_BED.
Writes OUT_PREFIX.records.tsv (one line per raw record) and OUT_PREFIX.summary.tsv."""
import sys, re, time, bisect, collections
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
raw_f, ps_f, flt_f, rep_f, al, outp = sys.argv[1:7]
log(f"inputs raw={raw_f} planesweep={ps_f} filtered={flt_f} repeats={rep_f} aligner={al} out={outp}")
key = lambda c: (c[0], c[2], c[3], c[4], c[5], c[7], c[8])
def keys(f):
    k = collections.Counter(key(l.split("\t")) for l in open(f)); return k
ps, flt = keys(ps_f), keys(flt_f)
rep = collections.defaultdict(list)
for l in open(rep_f):
    c = l.split("\t")
    if c[3] in ("Ty", "LTR"): rep[c[0]].append((int(c[1]), int(c[2])))
for k, v in rep.items():
    v.sort(); m = []
    for s, e in v:
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    rep[k] = [tuple(x) for x in m]
def ty(seq, s, e):
    iv = rep.get(seq, []); i = max(0, bisect.bisect_left(iv, (s, -1)) - 1); bp = 0
    while i < len(iv) and iv[i][0] < e: bp += max(0, min(e, iv[i][1]) - max(s, iv[i][0])); i += 1
    return bp / max(1, e - s)
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
hap = lambda s: "#".join(s.split("#")[:2])
LB = [(0, 1000, "<1k"), (1000, 5000, "1-5k"), (5000, 10000, "5-10k"), (10000, 50000, "10-50k"), (50000, 1 << 62, ">=50k")]
IB = [(0, .8, "<0.80"), (.8, .9, "0.80-0.90"), (.9, .95, "0.90-0.95"), (.95, .99, "0.95-0.99"), (.99, 1.01, ">=0.99")]
binof = lambda B, x: next(n for a, b, n in B if a <= x < b)
summ = collections.Counter(); n_raw = 0; missing = 0
with open(outp + ".records.tsv", "w") as o:
    o.write("aligner\tquery\tqs\tqe\tstrand\ttarget\tts\tte\tqlen_aln\tidentity\tpair\tty_q\tty_t\tty\tlen_bin\tid_bin\tstatus\n")
    for l in open(raw_f):
        c = l.rstrip("\n").split("\t"); k = key(c); n_raw += 1
        if c[0] == c[5]: st = "dropped_self"
        elif ps[k] == 0: st = "dropped_plane_sweep"
        elif flt[k] == 0: st = "dropped_scaffold"
        else: st = "kept"
        if st == "kept": flt[k] -= 1
        if ps[k] > 0 and st != "dropped_self": ps[k] -= 1
        L = int(c[3]) - int(c[2]); idt = int(c[9]) / int(c[10])
        pair = "self_seq" if c[0] == c[5] else ("same_chrom" if chrom(c[0]) == chrom(c[5]) else ("other_chrom_same_hap" if hap(c[0]) == hap(c[5]) else "other_chrom_other_hap"))
        tq, tt = ty(c[0], int(c[2]), int(c[3])), ty(c[5], int(c[7]), int(c[8]))
        isty = "Ty" if max(tq, tt) >= 0.5 else "non-Ty"
        lb, ib = binof(LB, L), binof(IB, idt)
        o.write(f"{al}\t{c[0]}\t{c[2]}\t{c[3]}\t{c[4]}\t{c[5]}\t{c[7]}\t{c[8]}\t{L}\t{idt:.4f}\t{pair}\t{tq:.3f}\t{tt:.3f}\t{isty}\t{lb}\t{ib}\t{st}\n")
        for dim, val in (("all", "all"), ("ty", isty), ("len", lb), ("identity", ib), ("pair", pair), ("ty_x_pair", f"{isty}|{pair}")):
            summ[dim, val, st, "records"] += 1; summ[dim, val, st, "bp"] += L
left = sum(v for v in flt.values() if v > 0)
log(f"raw records {n_raw}; filtered records not found among raw: {left}")
if left: sys.exit(f"ERROR: {left} filtered records are not raw records")
ST = ["kept", "dropped_self", "dropped_plane_sweep", "dropped_scaffold"]
with open(outp + ".summary.tsv", "w") as o:
    o.write("aligner\tdimension\tvalue\t" + "\t".join(f"{s}_{u}" for s in ST for u in ("records", "bp")) + "\n")
    for dim, val in sorted({(d, v) for d, v, _, _ in summ}):
        o.write(f"{al}\t{dim}\t{val}\t" + "\t".join(str(summ[dim, val, s, u]) for s in ST for u in ("records", "bp")) + "\n")
log("done")
