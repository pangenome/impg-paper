#!/usr/bin/env bash
# lambda01 cores 64-127: yeast12 FastGA and wfmash alignments, impg 9d150ec (before) vs feat/tpa-record-offsets (after).
# Inputs: tpa1 = FastGA TPA, tpa2 = FastGA + wfmash TPA in one index (file switches), paf = FastGA PAF.
# Each binary reads TPA through symlinks in its own directory with no .tpa.idx, so a .tpa.idx it writes shows up there;
# the after runs also go under strace (openat) to show that no .tpa.idx is opened.
# Outputs: query bed (-d 0, -d 10k, -x), bedpe, paf, refine, -o gfa per region, tiles -x; md5 per output in tables/yeast12.md5.tsv
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; source $Y/scripts/config.sh
W=$Y/ci-tmp/tpaoff/yeast12; A=$Y/align/yeast12; FA=$Y/input/yeast12.fa; RG=$Y/analysis/yeast12/region
declare -A BIN=([before]=$Y/impg-9d150ec/target/release/impg [after]=$Y/ci-tmp/tpaoff/impg/target/release/impg)   # in place: impg finds its bundled FastGA beside it
mkdir -p $W/tables; MD=$W/tables/yeast12.md5.tsv; TT=$W/tables/yeast12.time.tsv
echo -e "binary\tinput\toutput\tmd5\trows" > $MD; echo -e "binary\tinput\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb" > $TT
t() { local b=$1 i=$2 s=$3; shift 3; local rc=0; /usr/bin/time -f '%e\t%U\t%S\t%M' -o $W/time.tmp taskset -c 64-127 "$@" || rc=$?
  echo -e "$b\t$i\t$s\t$rc\t$(tail -1 $W/time.tmp)" >> $TT; log "$b $i $s exit $rc"; return $rc; }
for b in before after; do
  B=${BIN[$b]}; D=$W/$b; mkdir -p $D/aln $D/out; log "binary $b: $B ($($B --version))"
  ln -sfn $A/fastga/none/tpa/aln/alignments.tpa $D/aln/fastga.tpa; ln -sfn $A/wfmash/none/tpa/aln/alignments.tpa $D/aln/wfmash.tpa
  ln -sfn $A/fastga/none/paf/aln/alignments.paf $D/aln/fastga.paf
  [ $(find $D/aln -name '*.idx' | wc -l) -eq 0 ]
  printf '%s\n' $D/aln/fastga.tpa > $D/tpa1.txt; printf '%s\n' $D/aln/fastga.tpa $D/aln/wfmash.tpa > $D/tpa2.txt; printf '%s\n' $D/aln/fastga.paf > $D/paf.txt
  for i in tpa1 tpa2 paf; do
    tr=(); [[ $b == after ]] && tr=(strace -f -qq -e trace=openat -o $D/$i.index.strace)
    t $b $i index "${tr[@]}" $B index --alignment-list $D/$i.txt -i $D/$i.impg -t 32 > $D/$i.index.log 2>&1
    src=(--alignment-list $D/$i.txt -i $D/$i.impg --sequence-files $FA -t 32)
    while IFS=$'\t' read -r ctg a e name gs ge; do
      r=$ctg:$a-$e; p=$D/out/$i.$name
      [[ $b == after ]] && tr=(strace -f -qq -e trace=openat -o $p.strace)
      t $b $i $name.d0 "${tr[@]}" $B query "${src[@]}" -r $r -d 0 -o bed > $p.d0.bed 2> $p.log
      t $b $i $name.d10k $B query "${src[@]}" -r $r -d 10k -o bed > $p.bed 2>> $p.log
      t $b $i $name.x $B query "${src[@]}" -r $r -d 10k -x -o bed > $p.x.bed 2>> $p.log
      t $b $i $name.bedpe $B query "${src[@]}" -r $r -d 0 -o bedpe > $p.bedpe 2>> $p.log
      t $b $i $name.paf $B query "${src[@]}" -r $r -d 0 -o paf > $p.paf 2>> $p.log
      t $b $i $name.refine $B refine "${src[@]}" -r $r -d 10k --pansn-mode haplotype --support-output $p.refine.support.bed > $p.refine.tsv 2>> $p.log
      t $b $i $name.gfa $B query "${src[@]}" -r $r -d 10k -o gfa --deterministic --force-large-region -O $p >> $p.log 2>&1
    done < $RG/candidates.bed
    t $b $i tiles.x $B query "${src[@]}" -b $RG/tiles.bed -d 0 -x -m 2 -o bed > $D/out/$i.tiles.x.bed 2> $D/out/$i.tiles.log
  done
  log "$b: .tpa.idx in $D/aln: $(find $D/aln -name '*.idx' | wc -l)"
  (cd $D/out && for f in $(ls | grep -v '\.log$\|\.strace$' | sort); do echo -e "$b\t${f%%.*}\t${f#*.}\t$(md5sum < $f | cut -c1-32)\t$(wc -l < $f)"; done) >> $MD
done
log "after, strace openat lines: .tpa.idx $(cat $W/after/*.strace $W/after/out/*.strace | awk '/\.tpa\.idx/{n++} END{print n+0}'), .tpa $(cat $W/after/*.strace $W/after/out/*.strace | awk '/\.tpa"/{n++} END{print n+0}')"
log "outputs before vs after: $(join -t$'\t' <(awk -F'\t' '$1=="before"{print $2"."$3"\t"$4}' $MD | sort) <(awk -F'\t' '$1=="after"{print $2"."$3"\t"$4}' $MD | sort) | awk -F'\t' '{n++; s+=($2==$3)} END{print s" identical of "n}')"
for b in before after; do
  log "$b: tpa1 outputs identical to paf: $(join -t$'\t' <(awk -F'\t' -v b=$b '$1==b && $2=="tpa1"{print $3"\t"$4}' $MD | sort) <(awk -F'\t' -v b=$b '$1==b && $2=="paf"{print $3"\t"$4}' $MD | sort) | awk -F'\t' '$2==$3{printf "%s ", $1}')"
done
log done
