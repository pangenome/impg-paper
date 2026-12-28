#!/bin/bash
# Why does impg call the same wrong panel sequence (a magnet) in many people of a region? Every command in order, on lambda01. HG00514 is left out (load.py).
# J=PROCESSES go.sh STEP: calls right perm cosigt four classes ties others clean kind sum origin ref, or "all" for every step but right and cosigt. Work folder $Y, inputs of the folder above it: where.py, maskall.py, mask/, *.score.tsv, *.best.tsv
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-magnets; mkdir -p "$Y/tmp"; cd "$Y"; export J=${J:-36} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$S
P() { local s=$1; shift; date -u >&2; taskset -c 64-127,192-255 nice python3 "$S/$s.py" "$@"; }
PKN3=chr9_128702503_128720916; DRD4=chr11_627187_643988; ORC6=chr16_46689018_46699019; GCSH=chr16_81081641_81096825; R4="$PKN3 $DRD4 $ORC6 $GCSH"; CM="cmrg-hprc cmrg-hgsvc cmrg-new"
cosigt() {   # LIST: COSIGT again, to keep its reads per node
  cut -d' ' -f1,2 "$1" | sort -u | taskset -c 64-127,192-255 nice xargs -P 16 -L 1 bash "$S/cosrun.sh" index
  T=2 taskset -c 64-127,192-255 nice xargs -P 18 -L 1 bash "$S/cosrun.sh" sample < "$1" 2> cosigt.err; P coscheck; }
case $1 in
calls) P load;;   # every score table -> calls.pkl
right) for p in cmrg-hprc cmrg-hgsvc sv-hprc sv-hgsvc; do P goodmat $p $J; done; P thash $J;;   # right or wrong for every panel sequence and true haplotype
perm) P perm 1000 $J > perm.log;;   # question 1
cosigt)   # the four regions in all people, then every region with a magnet that is not a tie: the wrong people on it and 5 right people. The COSIGT graphs of sv-hgsvc are a copy of tux06:/scratch/guarracino/tmp/impg-paper/sv/run/cosigt in $Y/svgraphs/cosigt
  P coslist four > cos.four.list; cosigt cos.four.list; NOREADS=1 P maggraph $J mg.cos0 COSIGT; P coslist mg.cos0.hap.tsv > cos.mag.list; cosigt cos.mag.list;;
four)   # questions 2 and 3
  P gcsh1 > gcsh.txt; P gcsh2 >> gcsh.txt; P polya cmrg-hgsvc $J > polya.log; P polya cmrg-new $J >> polya.log
  for t in $CM; do for r in $PKN3 $DRD4 $ORC6; do P stretch $t $r; done; done > stretch.txt
  for t in $CM; do P runs $t $PKN3 128716950 128717300; P runs $t $DRD4 642000 643600; done > runs.txt
  P cfs $PKN3 128716950-128717300 $CM > cfs.txt; P cfs $DRD4 642000-643600 $CM >> cfs.txt
  P four-graph > four-graph.txt; for p in FastGA wfmash COSIGT; do for r in $PKN3 $DRD4; do P nodes4 cmrg-hgsvc $p $r; P nodes4 cmrg-new $p $r; done; done > nodes.txt
  export ALLWRONG=1; OUT=four.syng P magsyng $J $R4 > four.syng.log; P maggraph $J four.graph FastGA,wfmash,COSIGT $R4 > four.graph.log; OUT=four.loc P locmag $J $R4 > four.loc.log; P fourtab
  G=FastGA,wfmash,COSIGT; P ideal $J four.ideal $G four.graph.hap.tsv $R4 > four.ideal.log; TESTS=cmrg-new P perfect $J four.perfect $G four.graph.hap.tsv $R4 > four.perfect.log; HAPS=four.graph.hap.tsv P origin $J four.origin $G $R4 > four.origin.log; P foursum > four.clean.log;;
classes)   # question 4: every magnet of every test
  P magsyng $J > magsyng.log; P maggraph $J mg.fw FastGA,wfmash > mg.fw.log; P maggraph $J mg.cos COSIGT > mg.cos.log; P locmag $J > locmag.log
  { P magsum magsyng.mag.tsv reads; P magsum mg.fw.mag.tsv bases | tail -n +2; P magsum mg.cos.mag.tsv bases | tail -n +2; } > counterfactual.tsv;;
ties) P tiewhy $J mg.fw.hap.tsv mg.cos.hap.tsv > tiewhy.log; NOREADS=1 P tiew0 $J > tiew0.log; NOREADS=1 P tierand $J > tierand.log;;
others) P loo $J > loo.log; P loog $J loog.fw FastGA,wfmash mg.fw.hap.tsv > loog.fw.log; P loog $J loog.cos COSIGT mg.cos.hap.tsv > loog.cos.log;;
clean)   # who wins with error-free reads of the person's own two sequences?
  P ownsyng $J > ownsyng.log; P ideal $J ideal.fw FastGA,wfmash mg.fw.hap.tsv > ideal.fw.log; P ideal $J ideal.cos COSIGT mg.cos.hap.tsv > ideal.cos.log
  P perfect $J perfect.fw FastGA,wfmash mg.fw.hap.tsv > perfect.fw.log; P perfect $J perfect.cos COSIGT mg.cos.hap.tsv > perfect.cos.log
  export TESTS="cmrg-hprc cmrg-hgsvc"; P perfect $J check.fw FastGA,wfmash mg.fw.hap.tsv $PKN3 $DRD4 $ORC6 > check.fw.log; P perfect $J check.cos COSIGT mg.cos.hap.tsv $PKN3 $DRD4 $ORC6 > check.cos.log
  TESTS="sv-hprc sv-hgsvc" P perfect $J check.sv FastGA mg.fw.hap.tsv chr16_74196911_74614948 > check.sv.log; P idealcheck > idealcheck.log;;
kind) P comp $J > comp.log;;   # what the syncmers without reads are made of
sum) P final > classes.log;;
origin)   # which reads lie on the extra pieces of the magnets? With the aligner on the CMRG tests, exact reads only on all six tests
  export TESTS="$CM"; P origin $J origin.fw FastGA,wfmash > origin.fw.log; P origin $J origin.cos COSIGT > origin.cos.log; unset TESTS
  P exactorigin $J exactorigin FastGA,wfmash,COSIGT > exactorigin.log; P exsyng 4 > exsyng.log; P usp14 24 > usp14.log;;
ref) P refmag 4 > refmag.log; P lostmag 5 > lostmag.log;;   # GRCh38 as a magnet, and the missing reads in the whole read set (needs ../why-reads/target and ../why-reads/scan of whyreads_targets.py and whyreads_scan.sh)
all) for s in calls perm four classes ties others clean kind sum origin ref; do bash "$S/go.sh" $s; done;;
esac
date -u
