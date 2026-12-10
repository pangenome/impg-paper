#!/usr/bin/env python3
"""Divergence between S288C#0 and every other yeast11 haplotype on the 129 S288C#0 100 kb tiles, from the FastGA PAF.
Usage: 01-divergence.py PAF WINDOWS_TSV OUT_PREFIX
Takes the PAF records with query S288C#0 and a target on the same chromosome (target name without a trailing _N contig suffix),
clips each CIGAR (cg:Z) to the tile on the query axis and counts matches (=), mismatches (X), inserted and deleted bases and events.
Writes OUT_PREFIX.tiles.tsv (tile x haplotype) and OUT_PREFIX.haps.tsv (per haplotype, summed over tiles).
BLAST identity = matches / (matches + mismatches + inserted + deleted bases); gap-compressed identity = matches / (matches + mismatches + gap events).
Aligned fraction = tile bases covered by at least one record (union) / tile bases."""
import sys, re, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
paf, wtsv, out = sys.argv[1:4]
SPECIES = {"S288C#0": "S.cerevisiae", "ABA#0": "S.cerevisiae", "AIC#0": "S.cerevisiae", "CIH#1": "S.cerevisiae", "AIS#1": "S.cerevisiae", "AIS#2": "S.cerevisiae",
           "CBS432#0": "S.paradoxus", "YPS138#0": "S.paradoxus", "CR85#0": "S.kudriavzevii", "IFO1802#0": "S.kudriavzevii", "ZP591#0": "S.kudriavzevii"}
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
hap = lambda s: "#".join(s.split("#")[:2])
tiles = [l.rstrip("\n").split("\t") for l in open(wtsv)]
tiles = [(i, t[1], int(t[2]), int(t[3])) for i, t in enumerate(tiles) if t[4] == "tile"]
log(f"inputs: PAF {paf}, windows {wtsv}: {len(tiles)} tiles")
by_chr = collections.defaultdict(list)
for t in tiles: by_chr[t[1]].append(t)
C = collections.defaultdict(lambda: collections.Counter()); cover = collections.defaultdict(list)
n_rec = n_used = n_skip_other = 0
for l in open(paf):
    f = l.rstrip("\n").split("\t"); n_rec += 1
    if hap(f[0]) != "S288C#0" or f[0] not in by_chr: continue
    h = hap(f[5])
    if h == "S288C#0": continue
    if chrom(f[5]) != chrom(f[0]): n_skip_other += 1; continue
    qs, qe, strand = int(f[2]), int(f[3]), f[4]
    cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
    ops = [(int(n), o) for n, o in re.findall(r"(\d+)([=XIDM])", cg)]
    if "M" in [o for _, o in ops]: sys.exit(f"CIGAR with M (no =/X) in record {n_rec}")
    qlen = sum(n for n, o in ops if o in "=XI")
    if qlen != qe - qs: sys.exit(f"record {n_rec}: CIGAR query length {qlen} != {qe - qs}")
    n_used += 1
    for (ti, tchr, ts, te) in by_chr[f[0]]:
        if qe <= ts or qs >= te: continue
        cover[ti, h].append((max(qs, ts), min(qe, te)))
        c = C[ti, h]; q = qs if strand == "+" else qe  # query position before the next op, walking in CIGAR order
        for n, o in ops:
            if o == "D":
                if ts <= q < te or (strand == "-" and ts < q <= te): c["del_bp"] += n; c["del_ev"] += 1
                continue
            a, b = (q, q + n) if strand == "+" else (q - n, q)
            ov = max(0, min(b, te) - max(a, ts))
            if ov:
                k = {"=": "match", "X": "mismatch", "I": "ins_bp"}[o]; c[k] += ov
                if o == "I": c["ins_ev"] += 1
            q = b if strand == "+" else a
log(f"PAF records {n_rec}, S288C#0-query same-chromosome records used {n_used}, other-chromosome skipped {n_skip_other}")
def union(iv):
    s = 0; cs = ce = None
    for a, b in sorted(iv):
        if cs is None or a > ce:
            if cs is not None: s += ce - cs
            cs, ce = a, b
        else: ce = max(ce, b)
    return s + (ce - cs if cs is not None else 0)
haps = [h for h in SPECIES if h != "S288C#0"]
H = collections.defaultdict(collections.Counter)
with open(out + ".tiles.tsv", "w") as o:
    o.write("tile\tregion\thaplotype\tspecies\ttile_bp\taligned_bp\tmatch\tmismatch\tins_bp\tins_events\tdel_bp\tdel_events\n")
    for (ti, tchr, ts, te) in tiles:
        for h in haps:
            c = C[ti, h]; al = union(cover[ti, h])
            o.write(f"{ti}\t{tchr}:{ts}-{te}\t{h}\t{SPECIES[h]}\t{te - ts}\t{al}\t{c['match']}\t{c['mismatch']}\t{c['ins_bp']}\t{c['ins_ev']}\t{c['del_bp']}\t{c['del_ev']}\n")
            H[h].update(c); H[h]["tile_bp"] += te - ts; H[h]["aligned_bp"] += al
with open(out + ".haps.tsv", "w") as o:
    o.write("haplotype\tspecies\ttile_bp\taligned_bp\taligned_fraction\tblast_identity\tgap_compressed_identity\tevents_per_kb\n")
    for h in haps:
        c = H[h]; m = c["match"]; cols = m + c["mismatch"] + c["ins_bp"] + c["del_bp"]; ev = c["mismatch"] + c["ins_ev"] + c["del_ev"]
        row = f"{h}\t{SPECIES[h]}\t{c['tile_bp']}\t{c['aligned_bp']}\t{c['aligned_bp']/c['tile_bp']:.4f}\t{m/cols:.4f}\t{m/(m+ev):.4f}\t{1000*ev/(m+c['mismatch']+c['ins_bp']):.2f}"
        o.write(row + "\n"); log(row)
log("done")
