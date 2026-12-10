#!/usr/bin/env python3
"""Query-side statistics of S288C#0 alignments to CR85#0, IFO1802#0, ZP591#0 (S. kudriavzevii) and CBS432#0 (S. paradoxus control).
Usage: 03-stats.py W OUT_TSV   (reads W/scripts/runs.tsv, W/raw/LABEL/{TARGET.paf,TARGET.time,all.paf}, W/filt/LABEL/{all.paf,filter.time})
Per setting, filter state (raw = aligner output, filt = sweepga CLI filter) and target haplotype:
  frac_same / frac_any: S288C#0 bp (all 129 tiles = all 12,242,942 bp of S288C#0) covered by records on the same chromosome name / on any chromosome
  syn_frac: query bp summed over records on the same chromosome / over all records (synteny)
  tiles50: tiles with >= 50% of their bp covered on the same chromosome
  blast_id / gc_id: identity of same-chromosome records from the =/X/I/D CIGAR (cg:Z); blast = M/(M+X+I+D bp), gap-compressed = M/(M+X+gap events)
  other_blast_id: identity of other-chromosome records
  threads (runs before 02b-parallel.sh: 48, no .threads file), wall_s / cpu_s (user + system) / max_rss_kb: aligner run on that target (GNU time); filter_wall_s / filter_rss_kb: sweepga filter of the 4 targets together."""
import sys, os, re, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
W, out = sys.argv[1:3]
HAPS = {"CR85#0": "CR85", "IFO1802#0": "IFO1802", "ZP591#0": "ZP591", "CBS432#0": "CBS432"}
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2]); hap = lambda s: "#".join(s.split("#")[:2])
tiles = [(t[1], int(t[2]), int(t[3])) for t in (l.rstrip("\n").split("\t") for l in open(f"{W}/windows.tsv")) if t[4] == "tile"]
TOT = sum(e - s for _, s, e in tiles); log(f"{len(tiles)} tiles, {TOT} bp")
def union(iv):
    res = []
    for a, b in sorted(iv):
        if res and a <= res[-1][1]: res[-1][1] = max(res[-1][1], b)
        else: res.append([a, b])
    return res
def gtime(f):
    d = {}
    for l in open(f):
        if "Elapsed (wall clock)" in l:
            p = [float(x) for x in l.rsplit(" ", 1)[1].split(":")]; d["wall"] = sum(x * 60 ** i for i, x in enumerate(reversed(p)))
        if "Maximum resident" in l: d["rss"] = int(l.split()[-1])
        if "User time" in l or "System time" in l: d["cpu"] = d.get("cpu", 0) + float(l.split()[-1])
        if "Exit status" in l and int(l.split()[-1]) != 0: sys.exit(f"{f}: exit status {l.split()[-1]}")
    return d
def stats(paf):
    S = collections.defaultdict(collections.Counter); cov = collections.defaultdict(list)
    n = 0
    for l in open(paf):
        f = l.rstrip("\n").split("\t"); n += 1
        if hap(f[0]) != "S288C#0" or hap(f[5]) not in HAPS: sys.exit(f"{paf}: unexpected pair {f[0]} {f[5]}")
        h = hap(f[5]); same = chrom(f[0]) == chrom(f[5]); qs, qe = int(f[2]), int(f[3])
        cg = [x[5:] for x in f[12:] if x.startswith("cg:Z:")]
        if not cg: sys.exit(f"{paf}: record {n} without cg:Z")
        ops = re.findall(r"(\d+)([=XIDM])", cg[0])
        if any(o == "M" for _, o in ops): sys.exit(f"{paf}: record {n} CIGAR with M")
        c = S[h, same]; c["rec"] += 1; c["qbp"] += qe - qs
        for k, o in ops:
            k = int(k)
            if o == "=": c["m"] += k
            elif o == "X": c["x"] += k; c["ev"] += k
            else: c[o] += k; c["ev"] += 1
        cov[h, same].append((f[0], qs, qe))
    return S, cov, n
runs = [l.rstrip("\n").split("\t") for l in open(f"{W}/scripts/runs.tsv")]
o = open(out, "w")
o.write("setting\ttool\targs\tstate\thaplotype\trecords\tfrac_same\tfrac_any\tsyn_frac\ttiles50\tblast_id\tgc_id\tother_blast_id\tthreads\twall_s\tcpu_s\tmax_rss_kb\tfilter_wall_s\tfilter_rss_kb\n")
for label, tool, args in runs:
    ft = gtime(f"{W}/filt/{label}/filter.time")
    for state in ("raw", "filt"):
        S, cov, n = stats(f"{W}/{state}/{label}/all.paf")
        for h, short in HAPS.items():
            t = gtime(f"{W}/raw/{label}/{short}.time")
            U = {}
            for same in (True, False):
                bys = collections.defaultdict(list)
                for s, a, b in cov[h, same]: bys[s].append((a, b))
                U[same] = {s: union(v) for s, v in bys.items()}
            anyu = {s: union(U[True].get(s, []) + U[False].get(s, [])) for s in set(U[True]) | set(U[False])}
            usum = lambda d: sum(b - a for v in d.values() for a, b in v)
            t50 = 0
            for s, ts, te in tiles:
                cv = sum(max(0, min(b, te) - max(a, ts)) for a, b in U[True].get(s, []))
                t50 += cv >= 0.5 * (te - ts)
            cs, co = S[h, True], S[h, False]
            bid = lambda c: c["m"] / max(c["m"] + c["x"] + c["I"] + c["D"], 1)
            row = (f"{label}\t{tool}\t{args}\t{state}\t{h}\t{cs['rec'] + co['rec']}\t{usum(U[True]) / TOT:.4f}\t{usum(anyu) / TOT:.4f}\t"
                   f"{cs['qbp'] / max(cs['qbp'] + co['qbp'], 1):.4f}\t{t50}\t{bid(cs):.4f}\t{cs['m'] / max(cs['m'] + cs['ev'], 1):.4f}\t{bid(co):.4f}\t"
                   f"{open(f'{W}/raw/{label}/{short}.threads').read().strip() if os.path.exists(f'{W}/raw/{label}/{short}.threads') else 48}\t{t['wall']:.1f}\t{t['cpu']:.1f}\t{t['rss']}\t{ft['wall']:.1f}\t{ft['rss']}")
            o.write(row + "\n"); log(row)
log("done")
