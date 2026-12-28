#!/usr/bin/env bash
# One yeast example of each defect of impg similarity that the tests found (README.md, Defects of impg), and of a region where one long homolog
# changes the values of two others. The sign of the axes: 10-signs.sh.
# Usage: sbatch -w octopus02 -c 4 --mem 100G --wrap "bash $W/scripts/19-defects.sh"; writes WORKDIR/tables/defects.tsv
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$W/defects; mkdir -p $O; cd $O; rm -f *; T=$W/tables/defects.tsv; echo -e "defect\texample\timpg\texpected\tsource_of_expected" > $T
sim() { local r=$1; shift; $IMPG similarity -a $PAF -i $IDX --sequence-files $FA -r "$r" -d 25k --gfa-engine poa --delim '#' --delim-pos 2 -t 4 "$@"; }
# (1) gap runs cut by columns where both sequences have a gap
sim 'S288C#0#chrVIII:208042-238213' > 1.all.tsv; printf '%s\n' 'S288C#0#chrVIII' 'DBVPG6044#0#chrVIII' > 1.list; sim 'S288C#0#chrVIII:208042-238213' --subset-sequence-list 1.list > 1.alone.tsv
v() { awk -F'\t' -v a=$2 -v b=$3 -v c=$4 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["group.a"] == a && $h["group.b"] == b {print $h[c]}' $1; }
echo -e "gap_runs\tCUP1 S288C#0 DBVPG6044#0 estimated.identity\t$(v 1.all.tsv S288C#0 DBVPG6044#0 estimated.identity)\t$(v 1.alone.tsv S288C#0 DBVPG6044#0 estimated.identity)\timpg on the two haplotypes alone" >> $T
# (2) matches of haplotypes with several sequences
sim 'S288C#0#chrI:10000-20000' > 2.tsv; $IMPG query -a $PAF -i $IDX --sequence-files $FA -r 'S288C#0#chrI:10000-20000' -d 25k -o maf --force-large-region > 2.maf
$PY $W/scripts/maf2gfa.py 2.maf 2.gfa; odgi build -g 2.gfa -o 2.og; odgi similarity -i 2.og -D '#' -p 2 > 2.odgi.tsv
echo -e "several_sequences\tchrI:10000-20000 DBVPG6044#0 HLJ1#0 intersection\t$(v 2.tsv DBVPG6044#0 HLJ1#0 intersection)\t$(v 2.odgi.tsv DBVPG6044#0 HLJ1#0 intersection)\todgi similarity on the same alignment" >> $T
# (3) axis with the vector of a negative eigenvalue: v'Bv / v'v against the squared length that impg gives the axis
sim 'S288C#0#chrV:100000-110000' > 3.tsv; sim 'S288C#0#chrV:100000-110000' --pca --pca-components 7 > 3.pca.tsv
$PY - >> $T <<'PY'
import csv, numpy as np
R = list(csv.DictReader(open("3.tsv"), delimiter="\t")); H = sorted({r["group.a"] for r in R}); D = np.ones((len(H),) * 2); ix = {h: i for i, h in enumerate(H)}
for r in R: D[ix[r["group.a"]], ix[r["group.b"]]] = 1 - float(r["jaccard.similarity"])
C = np.eye(len(H)) - 1 / len(H); B = -.5 * C @ D ** 2 @ C
for k in (1, 7):
    v = np.zeros(len(H))
    for r in csv.DictReader(open("3.pca.tsv"), delimiter="\t"):
        if int(r["PC.rank"]) == k: v[ix[r["group"]]] = float(r["PC.value"])
    print("eigenvector", f"chrV:100000-110000 axis {k}, eigenvalue of the printed vector", f"{v @ B @ v / (v @ v):.6f}", f"{v @ v:.6f}", "squared length of the axis, numpy eigenvalue %.6f" % np.linalg.eigvalsh(B)[-k], sep="\t")
PY
# (4) strand of a merged homolog
q() { $IMPG query -a $PAF -i $IDX --sequence-files $FA -r 'S288C#0#chrVI:160000-170000' "$@"; }
q -d 25k -o maf --force-large-region | grep '^s CL216#0#chrVI' > 4.maf; q -o bed --no-merge --consider-strandness | grep '^CL216#0#chrVI' > 4.bed
echo -e "strand\tchrVI:160000-170000 homolog $(awk '{print $2 " " $4 " bp"}' 4.maf)\t$(awk '{print $5}' 4.maf)\t$(awk -F'\t' '{n[$6] += $3 - $2} END {print (n["+"] > n["-"] ? "+" : "-") " (pieces on +: " n["+"] + 0 " bp, on -: " n["-"] + 0 " bp)"}' 4.bed)\timpg query --no-merge --consider-strandness" >> $T
# (5) no defect of the code: the common alignment with and without the longest homolog of the region
R=S288C#0#chrXI:510000-520000; sim "$R" > 5.all.tsv; $IMPG query -a $PAF -i $IDX --sequence-files $FA -r "$R" -d 25k -o bed | cut -f1 | sort -u | grep -v '^AMM_1a#' > 5.list
sim "$R" --subset-sequence-list 5.list > 5.without.tsv
echo -e "long_homolog\tchrXI:510000-520000 AIG#0 BHH#0 jaccard.similarity\t$(v 5.all.tsv AIG#0 BHH#0 jaccard.similarity)\t$(v 5.without.tsv AIG#0 BHH#0 jaccard.similarity)\timpg without the homolog of AMM_1a (35,873 bp)" >> $T
# (6) SPOA returns an alignment below its own best score, and a vector build returns another one: two short pairs in two builds of impg 46ffa18 and in the SPOA builds of 21-spoa.sh
id() { echo -e "x\t$1" | $W/bin/pairs 1 msa | awk 'NR == 2 {printf "%.7f", $6 / ($6 + $7 + $9)}'; }
while read -r name a b; do
  m=${#a}; n=${#b}; o=6.$name; printf '>a\n%s\n>b\n%s\n' $a $b > $o.fa; samtools faidx $o.fa; printf 'b\t%d\t0\t%d\t+\ta\t%d\t0\t%d\t0\t%d\t60\tcg:Z:%dX%dD\n' $n $n $m $m $m $n $((m - n)) > $o.paf
  for x in $IMPG $W/bin/impg-vector; do $x similarity -a $o.paf --sequence-files $o.fa -r a:0-$m -d 0 --gfa-engine poa > $o.$(basename $x).tsv; done; printf 's a 0 %d + %d %s\ns b 0 %d + %d %s\n' $m $m $a $n $n $b > $o.maf
  for x in plain native new fixed; do $W/bin/spoa-$x < $o.maf 2> $o.$x.score > $o.$x.maf; done
  echo -e "$name\t$a $b estimated.identity\t$(v $o.impg.tsv a:0-$m b:0-$n estimated.identity)\t$(id $o.fixed.maf)\tSPOA with spoa.patch: score $(cut -f4 $o.fixed.score), its best score $(cut -f3 $o.plain.score), returned by our build $(cut -f4 $o.plain.score), by 4.1.6 $(cut -f4 $o.new.score), by a vector build $(cut -f4 $o.native.score), identity in the vector build of the same impg commit $(v $o.impg-vector.tsv a:0-$m b:0-$n estimated.identity)" >> $T
done <<< "traceback GCAGTGG GGCT
build GCCGAACGATGGAACTAGGCTCT GGGGGAACCCTCACTGAA"
cat $T; log done
