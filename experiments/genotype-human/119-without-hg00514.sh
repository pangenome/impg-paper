#!/usr/bin/env bash
# Takes HG00514 out of the human tests (user 2026-12-26: its assembly files are corrupted, and the HGSVC replaced them), then makes the tables and the summaries of causes/ again
# Usage, on lambda01, in this order: bash 119-without-hg00514.sh rows | tables | causes
set -euxo pipefail
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore; K=$R/with-HG00514; S=$R/new/scripts2; SV=$R/../sv-prelim/scripts; L1=loc.1.2.0--ha6fb395_0; L2=loc.1.8.2--hd612981_0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="taskset -c 64-127,192-255 nice python3"; date
case $1 in
rows)   # the person is a whole field of the row, the original files stay in with-HG00514
  cd "$R"
  for f in *.score.tsv new/*.score.tsv new/un64/*.score.tsv new/ratio64/*/*.score.tsv new/sv-new.best.tsv new/{mx,mxr,near,low,syngcls}.*.tsv new/{maskall,exactreads,shortk}.tsv; do
    n=$(grep -cP '(^|\t)HG00514(\t|$)' "$f" || [ $? = 1 ]); [ "$n" -gt 0 ] || continue
    mkdir -p "$K/$(dirname "$f")"; [ ! -e "$K/$f" ]; cp -p "$f" "$K/$f"
    grep -vP '(^|\t)HG00514(\t|$)' "$K/$f" > "$f.tmp"; [ $(($(wc -l < "$K/$f") - $(wc -l < "$f.tmp"))) -eq "$n" ]; mv "$f.tmp" "$f"; echo "removed $n rows of $f"
  done;;
tables)
  cd "$R"; PUB=$SV/resources/svs/cosigt_locityper_svs_hgsvcv3_30X.tsv.gz
  $P -I $SV/99-sv-tables.py cmrg-hgsvc.cosigt.score.tsv,cmrg-hgsvc.$L1.score.tsv,cmrg-hgsvc.$L2.score.tsv,cmrg-hgsvc.fastga.score.tsv,cmrg-hgsvc.wfmash.score.tsv,cmrg-hgsvc.syng.score.tsv - cmrg-hgsvc.tables.tsv
  $P -I $SV/99-sv-tables.py sv.complete.score.tsv,sv-hgsvc.$L1.score.tsv,sv-hgsvc.$L2.score.tsv "$PUB" sv-hgsvc.tables.tsv
  $P -I $SV/99-sv-tables.py new/un64/cmrg-hgsvc.syng.score.tsv - new/un64/cmrg-hgsvc.tables.tsv
  $P -I $SV/99-sv-tables.py new/un64/sv-hgsvc.syng.score.tsv "$PUB" new/un64/sv-hgsvc.tables.tsv
  cd new; $P -I $S/107-new-tables.py sv-new.cosigt.score.tsv,sv-new.fastga.score.tsv,sv-new.$L1.score.tsv,sv-new.$L2.score.tsv,sv-new.syng.score.tsv,sv-new.wfmash.score.tsv sv-new.best.tsv $S/resources/leave_all_out/cosigt_svs_*.tsv.gz sv-new.tables.tsv HG00731 HG00732 HG01890 HG03452;;
causes)   # in new514, a mirror of new without the results, because other jobs read new
  M=$R/new514; mkdir "$M"; cd "$M"; ln -s ../new/* .; rm -f -- *.txt *.pkl mx.SYNG.sv-hgsvc.tsv {syngcls,where}.*.tsv {maskall,exactreads,shortk,edits,outrule}.tsv; H=feat.hgsvc.cmrg.tsv; V=feat.hprc.sv.tsv
  C=un64/cmrg-hgsvc.syng.score.tsv; D=un64/sv-hgsvc.syng.score.tsv
  ( for t in cmrg-hprc cmrg-hgsvc cmrg-new cmrg-1X cmrg-2X cmrg-5X sv-hgsvc sv-hprc sv-new; do $P where.py $t > where.$t.txt; done
    $P exact.py cmrg-hgsvc $H > exact.cmrg-hgsvc.txt; $P exact.py sv-hgsvc $V > exact.sv-hgsvc.txt
    $P strata.py cmrg-hgsvc $H > strata.cmrg-hgsvc.txt; for t in sv-hgsvc sv-new; do $P strata.py $t $V > strata.$t.txt; done
    for t in cmrg-hgsvc sv-hgsvc sv-new; do $P gcrep.py $t > gcrep.$t.txt; done; $P lenout.py cmrg-hgsvc impgd > lenout.cmrg-hgsvc.txt; $P longidf.py > longidf.txt; $P longwhy.py > longwhy.txt; $P usp.py > usp.txt; $P usp2.py > usp2.txt; $P outrule.py > outrule.txt ) & a=$!
  ( for x in cmrg-hgsvc:$C sv-hgsvc:$D sv-new:sv-new.syng.score.tsv; do t=${x%%:*}; $P syngcls.py $t ${x#*:} 24 > syngcls.$t.txt; $P drop.py $t > drop.$t.txt; done; for t in cmrg-hprc cmrg-new sv-hprc; do ln -s ../new/syngcls.$t.tsv .; done; $P rest.py > rest.txt
    $P gcnode.py cmrg-hgsvc $C 24 > gcnode.cmrg-hgsvc.txt; $P gcnode.py sv-hgsvc $D 24 > gcnode.sv-hgsvc.txt; $P shortk.py 999 999 24 > shortk.txt; $P exactreads.py 999 999 24 > exactreads.txt ) & b=$!
  ( $P -I maskall.py classify > maskall.txt; for p in cmrg-hgsvc sv-hgsvc sv-hprc; do for i in impgd impgw; do $P capall.py graph $p $i 16 > capall.$p.$i.txt; $P tieall.py graph $p $i 16 > tieall.$p.$i.txt; done; done ) & c=$!
  ( $P mxsyng.py sv-hgsvc $D 8 > mxsyng.sv-hgsvc.log; $P mxsum.py > mxsum.txt; $P nearsum.py > nearsum.txt; $P lowsum.py > lowsum.txt; $P edits.py > edits.txt
    for t in cmrg-hgsvc sv-hgsvc; do echo "## $t: --max-outside-ratio 0 (first) against 0.2 (second)"; $P ratio64/cmp.py un64/$t.syng.score.tsv ratio64/$t.score/$t.syng.score.tsv; done > ratio64.txt ) & d=$!
  wait $a; wait $b; wait $c; wait $d
  for f in syngcls.cmrg-hgsvc syngcls.sv-hgsvc syngcls.sv-new mx.SYNG.sv-hgsvc maskall; do cmp <(sort $f.tsv) <(sort ../new/$f.tsv); echo "same rows as the filtered table: $f"; done;;   # a new run and the removal of the rows agree
esac
date; echo "$1 done"
