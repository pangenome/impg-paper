#!/usr/bin/env bash
# Same outputs from impg 46ffa18 (A), the 28 byte tree entry (B), the same with shorter entries on disk (C), and C reading the IMPGIDX5 index that A wrote (CA).
# yeast12: FastGA PAF, TPA, 1ALN. sub48 (48 haplotypes): FastGA PAF. Every command that reads the index.
# Other builds of 15-entry-build.sh: EQ=folder VA=main5816381 VC=idx5816381 (2026-12-27, the branch on impg main 5816381).
# Usage: 16-entry-equal.sh submit (octopus01) | run A|B|C|CA (one node each, CA waits for A) | compare
set -euxo pipefail
P=/moosefs/guarracino/tmp/impg-paper/hprc-index; EQ=${EQ:-equal}; W=$P/entry28/$EQ; I=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; T=$P/shredtools-env/bin/time
log() { echo "[$(date '+%F %T %Z')] $*"; }
case $1 in
submit) mkdir -p $W; for x in ${2:-A:octopus06 B:octopus07 C:octopus08 CA:octopus11}; do sbatch --parsable -w ${x#*:} --exclusive -J e28.${x%:*} -o $W/${x%:*}.log --wrap "bash $(realpath $0) run ${x%:*}"; done;;
run) b=$2; declare -A V=([A]=${VA:-46ffa18} [B]=entry28 [C]=${VC:-short28} [CA]=${VC:-short28}); X=$P/build-${V[$b]}/target/release/impg # impg finds FastGA next to it
  D=/scratch/guarracino/tmp/impg-paper/entry28.$EQ.$b; mkdir -p $D/aln $D/out $W/idx; log "$b $X $($X --version) $(md5sum < $X) $(hostname)"
  cp $I/{yeast12.fa,yeast12.fa.fai,sub48.fa,sub48.fa.fai} $D/; for f in y12.paf y12.fastga.tpa sub48.paf; do ln -sfn $I/$f $D/aln/$f; done; ln -sfn $P/y12-1aln/y12.fastga.1aln $D/aln/y12.fastga.1aln
  echo -e "binary\tinput\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb" > $D/time.tsv
  t() { local n=$1 rc=0; shift; $T -f '%e\t%U\t%S\t%M' -o $D/t "$@" || rc=$?; echo -e "$b\t$i\t$n\t$rc\t$(tail -1 $D/t)" >> $D/time.tsv; [ $rc -eq 0 ] || { log "FAILED $b $i $n" >> $W/failed; return $rc; }; }
  for i in y12.paf y12.fastga.tpa y12.fastga.1aln sub48.paf; do
    FA=$D/yeast12.fa; TL=$I/y12.tiles.bed; [ $i = sub48.paf ] && FA=$D/sub48.fa
    # the alignment list is part of the index: relative names, so that B can read the index of A
    cd $D/aln; o=$D/out/$i; s=(-a $i -i $i.impg --sequence-files $FA); L=$D/out/$i.log; ap=(); [[ $i == *.paf ]] || ap=(--approximate)
    if [ $b = CA ]; then while [ ! -e $W/idx/$i.done ]; do sleep 5; done; cp $W/idx/$i.impg .; else t index $X index -a $i -i $i.impg -f --sequence-files $FA -t 32 > $L 2>&1; [ $b != A ] || { cp $i.impg $W/idx/; touch $W/idx/$i.done; }; fi
    head -c 8 $i.impg; stat -c ' %s %n' $i.impg
    t stats $X stats "${s[@]}" -t 32 > $o.stats 2>> $L
    for f in bed bedpe paf; do t tiles.$f $X query "${s[@]}" -b $TL -d 0 -o $f -t 32 > $o.tiles.$f 2>> $L; done
    for m in 1 2 3; do t tiles.x$m $X query "${s[@]}" -b $TL -d 0 -x -m $m -o bedpe -t 32 > $o.tiles.x$m.bedpe 2>> $L; done
    t tiles.dfs $X query "${s[@]}" -b $TL -d 0 -x --transitive-dfs -m 2 -o bedpe -t 32 > $o.tiles.dfs.bedpe 2>> $L
    [ ${#ap[@]} -eq 0 ] || for x in "" "-x -m 2"; do t "tiles.approx$x" $X query "${s[@]}" -b $TL -d 0 $x --approximate --min-transitive-len 101 -o bedpe -t 32 > "$o.tiles.approx${x// /}.bedpe" 2>> $L; done
    t depth.chrV $X depth "${s[@]}" -r S288C#0#chrV:0-583092 -t 32 > $o.chrV.depth 2>> $L
    t depth $X depth "${s[@]}" --window-size 10000 -t 32 > $o.depth 2>> $L
    t partition $X partition "${s[@]}" -w 100000 -d 10000 -m 2 -o bed --output-folder $D/out/$i.part -t 32 >> $L 2>&1; cat $D/out/$i.part/* > $o.partition.bed; rm -r $D/out/$i.part
    while IFS=$'\t' read -r c a e n x; do r=$c:$a-$e
      t $n.gfa $X query "${s[@]}" -r $r -d 10k -o gfa --deterministic --force-large-region -O $o.$n -t 32 >> $L 2>&1
      t $n.refine $X refine "${s[@]}" -r $r -d 25k --pansn-mode haplotype -t 32 > $o.$n.refine.tsv 2>> $L
      t $n.similarity $X similarity "${s[@]}" -r $r -d 10k --gfa-engine poa --delim '#' --delim-pos 2 -t 32 > $o.$n.similarity.tsv 2>> $L; done < $I/y12.candidates.bed
    # one index per file
    [ $i = sub48.paf ] || t perfile $X query -a $i --sequence-files $FA --index-mode per-file -b $TL -d 0 -x -m 2 -o bedpe -t 32 > $o.perfile.bedpe 2>> $L
    log "$i done"; done
  cd $D/out; for f in $(ls | grep -v '\.log$' | sort); do echo -e "$f\t$(md5sum < $f | cut -c1-32)\t$(wc -l < $f)"; done > $W/$b.md5.tsv; cp $D/time.tsv $W/$b.time.tsv; log "all done";;
compare) cd $W; for b in $(ls *.md5.tsv | sed "s/.md5.tsv//" | grep -v "^A$"); do diff <(cut -f1 A.md5.tsv) <(cut -f1 $b.md5.tsv); paste A.md5.tsv $b.md5.tsv | awk -F'\t' -v b=$b '{n++; if ($2 == $5) e++; else print "DIFFERENT", b, $1; r += $3; if ($3 == 0) z = z " " $1} END {print b, "equal", e + 0, "of", n, "outputs,", r, "rows, empty:", z}'; done;;
esac
