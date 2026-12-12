#!/usr/bin/env python3
"""Confirmed truth (README "Confirmed truth"): a D'Angiolo homozygous S. paradoxus interval of strain X is confirmed when an ORF that
Peter et al. 2018 list as introgressed from S. paradoxus (Table S3) and present in X (genesMatrix_PresenceAbsence) lies fully inside it,
with the ORF placed by the primary minimap2 -cx asm20 alignment of its sequence to DBVPG6765#0. Also reports the mapping quality
(mapq, identity, ORFs with secondary or supplementary alignments, ORFs on a chromosome other than their S288C ortholog's), intervals
overlapped (>= 1 bp, information only) and intervals shorter than the shortest introgressed ORF present in the strain.
Usage: 54-peter-confirm.py ORF_PAF ORF_TSV STRAIN_ORFS_TSV INTERVALS_HOM_TSV OUT_TSV"""
import csv, statistics, sys, time
from collections import Counter, defaultdict
PAF, OT, SO, IV, OUT = sys.argv[1:6]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
ROM = dict(zip("ABCDEFGHIJKLMNOP", "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()))
orf = {r["annotation_name"]: r for r in rd(OT)}
prim, other = {}, Counter()
for l in open(PAF):
    f = l.rstrip("\n").split("\t")
    if "tp:A:P" in f[12:]:
        if f[0] in prim:
            other[f[0]] += 1  # supplementary alignment (also tp:A:P)
        else:
            prim[f[0]] = f
    else:
        other[f[0]] += 1
log("%d ORFs, %d with a primary alignment, %d without; %d with a secondary or supplementary alignment" % (len(orf), len(prim), len(orf) - len(prim), sum(1 for o in orf if other[o])))
mq = [int(f[11]) for f in prim.values()]; idt = [int(f[9]) / int(f[10]) for f in prim.values()]; qc = [(int(f[3]) - int(f[2])) / int(f[1]) for f in prim.values()]
q = lambda v: "min %.3f, 5%% %.3f, median %.3f, max %.3f" % (min(v), sorted(v)[len(v) // 20], statistics.median(v), max(v))
log("primary mapq: %s; mapq 0: %d, < 5: %d, 60: %d" % (q(mq), sum(1 for x in mq if x == 0), sum(1 for x in mq if x < 5), sum(1 for x in mq if x == 60)))
log("primary identity (matches / block length): %s" % q(idt))
log("primary query coverage: %s" % q(qc))
chk = Counter()
for o, f in prim.items():
    s = orf[o]["sgd_ortholog"]
    if len(s) >= 3 and s[0] == "Y" and s[1] in ROM:
        chk["same" if f[5].split("#")[-1] == "chr" + ROM[s[1]] else "different"] += 1
    else:
        chk["no S288C systematic name"] += 1
log("primary chromosome against the S288C ortholog's: %s" % dict(chk))
pres = defaultdict(set)
for r in rd(SO):
    pres[{"CPG": "CPG_1a"}.get(r["strain"], r["strain"])].add(r["annotation_name"])
out = open(OUT, "w")
out.write("haplotype\tdbvpg_contig\tdbvpg_start\tdbvpg_end\tlength\tconfirmed\tconfirming_orfs\toverlapping_orfs\tshorter_than_shortest_orf\n")
tot = defaultdict(Counter)
for r in rd(IV):
    h, c, a, b = r["haplotype"], r["dbvpg_contig"], int(r["dbvpg_start"]), int(r["dbvpg_end"])
    inside = [o for o in pres[h] if o in prim and prim[o][5] == c and int(prim[o][7]) >= a and int(prim[o][8]) <= b]
    ovl = [o for o in pres[h] if o in prim and prim[o][5] == c and int(prim[o][7]) < b and int(prim[o][8]) > a]
    short = b - a < min(int(orf[o]["length"]) for o in pres[h])
    out.write("\t".join(map(str, [h, c, a, b, b - a, "yes" if inside else "no", ",".join(sorted(inside)) or "-", len(ovl), "yes" if short else "no"])) + "\n")
    t = tot[h]; t["n"] += 1; t["bp"] += b - a; t["conf"] += bool(inside); t["conf_bp"] += (b - a) * bool(inside); t["ovl"] += bool(ovl); t["short"] += short
    t["unconf_short"] += (not inside) and short; t["unconf_ovl"] += (not inside) and bool(ovl)
for h, t in tot.items():
    log("%s: %d of %d intervals confirmed (%d of %d bp); overlapped by an ORF %d; shorter than the shortest present ORF (%d bp) %d; unconfirmed: %d, of which shorter than that ORF %d, overlapped but not containing %d, %d bp" %
        (h, t["conf"], t["n"], t["conf_bp"], t["bp"], t["ovl"], min(int(orf[o]["length"]) for o in pres[h]), t["short"], t["n"] - t["conf"], t["unconf_short"], t["unconf_ovl"], t["bp"] - t["conf_bp"]))
log("wrote " + OUT)
