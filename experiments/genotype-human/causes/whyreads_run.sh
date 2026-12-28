#!/bin/bash
# Why do the reads lack the 63 bases of the syncmers? Every step in order, on lambda01 (about 40 cores, 700 GB of memory for whyreads_whole.py with 12 people at a time). The tables of causes/results/whyreads.* come from here.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-reads/whyreads_env.sh
J=${J:-36}; P4="cmrg-hprc cmrg-hgsvc sv-hprc sv-hgsvc"; P6="$P4 cmrg-new sv-new"; mkdir -p logs
D=/mnt/nvme3n1/guarracino/impg-paper/yeast235/deps/prefix; C='g++ -O3 -march=znver3 -std=c++17'; $C -I$D/include -o whyreads_scan whyreads_scan.cpp -L$D/lib -lhts -lz -Wl,-rpath,$D/lib; $C -o whyreads_cov whyreads_cov.cpp   # ./bwa is bwa 0.7.18
for p in $P4; do $T python3 whyreads_prep.py "$p" "$J"; done
for t in $P6; do $T python3 whyreads_place.py "$t" "$J" > "place.$t.log" 2>&1; done   # recruited reads on the two true sequences
python3 -c "import sys; sys.path.insert(0,'.'); from whyreads_common import *; pickle.dump({(r,os.path.basename(p)[:-4]) for p in glob.glob(W+'/place/sv-new/*.pkl') for r,v in pickle.load(open(p,'rb')).items() if v[0]=='ok'},open(W+'/placed.sv-new.pkl','wb'))"   # sv-new: the right sample-regions that were placed
$T python3 whyreads_targets.py "$J" > targets.log 2>&1
xargs -a people.txt -P "$J" -I{} bash -c 'bash whyreads_scan.sh asm {} 1 > logs/asm.{}.log 2>&1'   # 31-mers that only the regions have
$T python3 whyreads_flag.py > flag.log 2>&1
xargs -a people.txt -P $((J/6)) -I{} bash -c 'bash whyreads_scan.sh reads {} 6 > logs/reads.{}.log 2>&1'   # whole read sets
for t in $P6; do $T python3 whyreads_lost.py "$t" "$J" > "lost.$t.log" 2>&1; done   # reads that the recruitment did not take
$T python3 whyreads_shared.py targets "$J" > shared.targets.log 2>&1   # not recruited or no reads at the places that the rest of the assembly repeats
xargs -a people.txt -P "$J" -I{} bash -c 'bash whyreads_scan.sh shared {} 1 > logs/shared.{}.log 2>&1'
$T python3 whyreads_shared.py places "$J" > shared.places.log 2>&1; $T python3 whyreads_shared.py count $((J/2)) > shared.count.log 2>&1; $T python3 whyreads_shared.py full 3 HG00096,HG00438,NA18939 > shared.full.log 2>&1; $T python3 whyreads_shared.py table 3 HG00096,HG00438,NA18939 > shared.check.txt; $T python3 whyreads_shared.py table "$J" > shared.log 2>&1
for st in hprc hgsvc; do $T python3 whyreads_whole.py $((J/3)) 3 $st > whole.$st.log 2>&1; done   # reads of another place
for t in $P6; do $T python3 whyreads_ends.py "$t" "$J" > "ends.$t.log" 2>&1; $T python3 whyreads_sum.py "$t" "$J" > "sum.$t.txt" 2>&1; $T python3 whyreads_err.py "$t" "$J" > "err.$t.txt" 2>&1; done
$T python3 whyreads_others.py "$J" > others.txt
for t in $P4; do   # which part of the wrong calls, and why the other programs lose less
  $T python3 whyreads_graph.py "$t" "$J" "$([ "$t" = cmrg-hprc ] && echo all || echo fast)" > "graph.$t.log" 2>&1; $T python3 whyreads_align.py "$t" "$J" > "align.$t.log" 2>&1; $T python3 whyreads_align.py "$t" "$J" control > "control.$t.log" 2>&1
  for s in decide vote unplaced rates; do $T python3 whyreads_$s.py "$t" "$J" > "$s.$t.log" 2>&1; done
  $T python3 whyreads_decide.py "$t" "$J" impgw > "decide.$t.impgw.log" 2>&1
done
for t in $P4; do for g in impgd impgw cosigt; do [ "$t.$g" = sv-hgsvc.cosigt ] || { $T python3 whyreads_blind.py "$t" "$J" $g > "blind.$t.$g.log" 2>&1; $T python3 whyreads_mask.py "$t" "$J" $g > "mask.$t.$g.log" 2>&1; }; done; [ "${t%%-*}" = sv ] || $T python3 whyreads_mask.py "$t" "$J" impgd every > "mask.$t.impgd.every.log" 2>&1; done   # the mask of the graphs, the COSIGT graphs of sv-hgsvc are not on disk
for t in cmrg-hprc cmrg-hgsvc sv-hprc; do $T python3 whyreads_cosigt.py "$t" "$J" fast > "cosigt.$t.log" 2>&1; done
for t in cmrg-new sv-new; do $T python3 whyreads_align.py $t "$J" fills > align.$t.log 2>&1; done
$T python3 whyreads_locbam.py "$J" > locbam.log 2>&1
$T python3 whyreads_origin.py $((J/2)) > origin.txt   # where the reads lie in the CRAM that the recruitment did not take
for x in "cmrg-hgsvc HG00096" "cmrg-hprc HG01891" "sv-hprc HG00438" "sv-hgsvc NA18939"; do $T python3 whyreads_known.py $x 16; done > known.txt   # known answers
for x in "cmrg-hgsvc HG00096" "cmrg-hprc HG00438" "sv-hprc HG00621" "sv-hgsvc HG02011"; do $T python3 whyreads_wholeknown.py $x 3; done > wholeknown.txt
$T python3 whyreads_tables.py out
