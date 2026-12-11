#!/usr/bin/env python3
"""Summaries for 12-endcalls.sh. Usage: 12-endcalls.py OUTDIR SPECIES_TSV SGD_GFF_GZ
identity.tsv: best minimap2 hit (most matching bases) of each piece on each haplotype, from the mapping on all 176 haplotypes and the
mapping on the 20 outgroups alone; identity = matches / alignment block length.
summary.tsv: per piece, the nearest S. paradoxus, S. kudriavzevii and S. cerevisiae haplotype (excluding the query haplotype).
xy.tsv: bp of each piece covered by S288C X and Y' elements (union of minimap2 target intervals) and their best identity.
s288c.tsv: where the best SGD R64 hit of each piece lies, with the SGD features it overlaps."""
import collections, gzip, sys, time

def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), flush=True)

def union_bp(iv):
    tot, cur = 0, None
    for s, e in sorted(iv):
        if cur and s <= cur[1]:
            cur[1] = max(cur[1], e)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [s, e]
    return tot + (cur[1] - cur[0] if cur else 0)

o, sp_tsv, gff = sys.argv[1:4]
SP = dict(l.rstrip("\n").split("\t") for l in open(sp_tsv))
pieces = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(o + "/pieces.fa.fai")}
qhap = {}
for l in open(o + "/pieces.bed"):
    c, s, e, n = l.split()
    qhap[n] = "#".join(c.split("#")[:2])
best = {}
for src in ("pieces.vs_all.paf", "pieces.vs_out.paf"):
    n = 0
    for l in open(o + "/" + src):
        f = l.rstrip("\n").split("\t")
        n += 1
        h = "#".join(f[5].split("#")[:2])
        k = (f[0], h)
        m, blk = int(f[9]), int(f[10])
        if k not in best or m > best[k][0]:
            best[k] = (m, blk, int(f[3]) - int(f[2]), f[5], int(f[7]), int(f[8]), f[4])
    log("%s: %d records, %d piece-haplotype pairs so far" % (src, n, len(best)))
with open(o + "/identity.tsv", "w") as out:
    out.write("piece\thaplotype\tspecies\taligned_query_bp\tpiece_bp\tmatches\tblock_len\tidentity\ttarget\ttarget_start\ttarget_end\tstrand\n")
    for (p, h), (m, blk, q, t, ts, te, st) in sorted(best.items()):
        out.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%.4f\t%s\t%d\t%d\t%s\n" % (p, h, SP[h], q, pieces[p], m, blk, m / blk, t, ts, te, st))
with open(o + "/summary.tsv", "w") as out:
    out.write("piece\tpiece_bp\tspecies\tnearest_haplotype\tidentity\taligned_query_bp\thaplotypes_with_hit\n")
    for p in pieces:
        for sp in ("Saccharomyces paradoxus", "Saccharomyces kudriavzevii", "Saccharomyces cerevisiae"):
            hs = [(v[0], h, v) for (pp, h), v in best.items() if pp == p and SP[h] == sp and h != qhap[p]]
            if not hs:
                out.write("%s\t%d\t%s\tnone\tNA\t0\t0\n" % (p, pieces[p], sp))
                log("%s: no hit on %s" % (p, sp))
                continue
            m, h, v = max(hs)
            out.write("%s\t%d\t%s\t%s\t%.4f\t%d\t%d\n" % (p, pieces[p], sp, h, v[0] / v[1], v[2], len(hs)))
            log("%s (%d bp): nearest %s %s identity %.4f over %d aligned bp; %d haplotypes of the species hit" % (
                p, pieces[p], sp, h, v[0] / v[1], v[2], len(hs)))
# X and Y' elements on the pieces
cov = collections.defaultdict(list)
idn = collections.defaultdict(float)
names = collections.defaultdict(set)
for l in open(o + "/xy.vs_pieces.paf"):
    f = l.rstrip("\n").split("\t")
    typ = f[0].split("|")[0]
    cov[f[5], typ].append((int(f[7]), int(f[8])))
    idn[f[5], typ] = max(idn[f[5], typ], int(f[9]) / int(f[10]))
    names[f[5], typ].add(f[0].split("|")[1])
with open(o + "/xy.tsv", "w") as out:
    out.write("piece\tpiece_bp\telement\tcovered_bp\tfraction\tbest_identity\telements_hitting\n")
    for p in pieces:
        for typ in ("X_element", "Y_prime_element"):
            b = union_bp(cov[p, typ])
            out.write("%s\t%d\t%s\t%d\t%.3f\t%s\t%d\n" % (p, pieces[p], typ, b, b / pieces[p], "%.4f" % idn[p, typ] if b else "NA", len(names[p, typ])))
            log("%s: %s covers %d of %d bp (%.3f), best identity %s, %d distinct S288C elements" % (
                p, typ, b, pieces[p], b / pieces[p], "%.4f" % idn[p, typ] if b else "NA", len(names[p, typ])))
# S288C location and SGD features
feat = collections.defaultdict(list)
with gzip.open(gff, "rt") as g:
    for l in g:
        if l.startswith("##FASTA"):
            break
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "X_element", "Y_prime_element", "telomere", "tRNA_gene", "long_terminal_repeat", "LTR_retrotransposon"):
            continue
        nm = [x[5:] for x in f[8].split(";") if x.startswith("Name=")]
        gn = [x[5:] for x in f[8].split(";") if x.startswith("gene=")]
        feat[f[0]].append((int(f[3]) - 1, int(f[4]), f[2], (nm[0] if nm else "?") + ("/" + gn[0] if gn else "")))
sgd = collections.defaultdict(list)
for l in open(o + "/pieces.vs_sgd.paf"):
    f = l.rstrip("\n").split("\t")
    sgd[f[0]].append((int(f[3]) - int(f[2]), f[5], int(f[7]), int(f[8]), int(f[9]) / int(f[10]), int(f[2]), int(f[3])))
with open(o + "/s288c.tsv", "w") as out:
    out.write("piece\tR64_chrom\tR64_start\tR64_end\tidentity\tquery_start\tquery_end\tfeatures\n")
    for p in pieces:
        if not sgd[p]:
            out.write("%s\tnone\tNA\tNA\tNA\tNA\tNA\t\n" % p)
            log("%s: no R64 hit" % p)
        for q, c, ts, te, idn, qs, qe in sorted(sgd[p], reverse=True):
            fs = ["%s:%s" % (t, nm) for s, e, t, nm in feat[c] if s < te and e > ts]
            out.write("%s\t%s\t%d\t%d\t%.4f\t%d\t%d\t%s\n" % (p, c, ts, te, idn, qs, qe, ",".join(fs)))
            log("%s: R64 hit query %d-%d -> %s:%d-%d identity %.4f, features %s" % (p, qs, qe, c, ts, te, idn, ",".join(fs)))
log("end")
