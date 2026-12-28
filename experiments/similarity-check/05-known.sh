#!/usr/bin/env bash
# impg similarity on sequences with a known answer (known.py), all together and pair by pair.
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$W/known; mkdir -p $O; cd $O; rm -f known.*; $PY $W/scripts/known.py $O; samtools faidx known.fa
run() { $IMPG similarity -a known.paf -i known.impg --sequence-files known.fa -r ref#0#chr1:0-10000 -d 25k --gfa-engine poa -t 1 "$@"; }
$IMPG index -a known.paf -i known.impg --sequence-files known.fa -t 1 2> index.log
run --delim '#' --delim-pos 2 > hap.tsv 2> hap.log; run > ind.tsv 2> ind.log
for p in snp ins del dup half mid inv; do printf '%s\n' ref#0#chr1 $p#0#chr1 > $p.list; run --subset-sequence-list $p.list > pair.$p.tsv 2> pair.$p.log; done
$IMPG query -a known.paf -i known.impg --sequence-files known.fa -r ref#0#chr1:0-10000 -d 25k -o maf --force-large-region > msa.maf 2> maf.log
echo -e "known\t$O/msa.maf" | $W/bin/pairs 1 > pairs.tsv
$PY - <<'PY' | tee $W/tables/known.tsv
import csv
rows = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
hap = {(r["group.a"], r["group.b"]): r for r in rows("hap.tsv")}
names = [l.split()[1] for l in open("msa.maf") if l.startswith("s ")]; P = {frozenset((names[int(r["i"])], names[int(r["j"])])): r for r in rows("pairs.tsv")}
print("a", "b", "true_identity", "impg_12_sequences", "impg_12_sequences_gaps_joined", "impg_pair_alone", "edlib", "ksw2", "true_jaccard", "impg_jaccard", sep="\t")
gc = lambda r, p: "%.7f" % (int(r[p + "_eq"]) / (int(r[p + "_eq"]) + int(r[p + "_x"]) + int(r[p + "_gaps"])))
for t in rows("truth.tsv") + [dict(a="inv#0", b="ref#0", identity="NA", jaccard="NA")]:
    a, b = t["a"], t["b"]; h = hap[a, b]; r = P.get(frozenset((a + "#chr1", b + "#chr1"))); alone = "NA"
    if b == "ref#0": alone = [x for x in rows(f"pair.{a[:-2]}.tsv") if x["group.a"].startswith(a) and x["group.b"].startswith(b)][0]["estimated.identity"]
    j, e, k = (gc(r, "msa"), gc(r, "ed"), gc(r, "af")) if b == "ref#0" else ("NA",) * 3
    print(a, b, t["identity"], h["estimated.identity"], j, alone, e, k, t["jaccard"], h["jaccard.similarity"], sep="\t")
PY
# What ksw2 finds between sequences that share nothing: every 25th window of S288C, as it is and with its bases in random order
samtools faidx $FA $(awk 'NR % 25 == 1 {print $1 ":" $2 + 1 "-" $3}' $W/bed/windows.bed) > windows.fa
$PY - <<'PY'
import random
random.seed(1); S = [x.split("\n", 1) for x in open("windows.fa").read()[1:].split("\n>")]; S = [(n, s.replace("\n", "").upper()) for n, s in S]
for p, V in (("windows", S), ("shuffled", [(n, "".join(random.sample(s, len(s)))) for n, s in S])): print(*(f"s {n} 0 {len(s)} + {len(s)} {s}" for n, s in V), sep="\n", file=open(f"{p}.maf", "w"))
PY
printf '%s\n' "windows	$O/windows.maf" "shuffled	$O/shuffled.maf" | $W/bin/pairs 8 > unrelated.pairs.tsv
$PY - <<'PY' | tee $W/tables/unrelated.tsv
import numpy as np
h, *V = [l.split("\t") for l in open("unrelated.pairs.tsv").read().splitlines()]; c = {n: i for i, n in enumerate(h)}
print("sequences", "pairs", "measure_in_ksw2_alignment", "min", "median", "p99", "max", sep="\t")
for s in ("windows", "shuffled"):
    X = np.array([v[1:] for v in V if v[0] == s], float); g = lambda n: X[:, c[n] - 1]; L = g("len_i") + g("len_j")
    for n, y in (("gap_compressed_identity", g("af_eq") / (g("af_eq") + g("af_x") + g("af_gaps"))), ("jaccard", g("af_eq") / (L - g("af_eq"))), *((f"jaccard_run{k}", g(f"af_run{k}") / (L - g(f"af_run{k}"))) for k in (15, 20, 30)), *((f"jaccard_good{k}", g(f"af_good{k}") / (L - g(f"af_good{k}"))) for k in (45, 48))): print(s, len(X), n, *(f"{q:.6f}" for q in np.percentile(y, [0, 50, 99, 100])), sep="\t")
PY
