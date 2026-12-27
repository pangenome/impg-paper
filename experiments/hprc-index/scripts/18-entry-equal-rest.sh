#!/usr/bin/env bash
# What 16-entry-equal.sh does not run, on the same inputs and indexes: untangle as in Fig. 5 (PHR windows, and each S. cerevisiae haplotype against all others) and with -w auto,
# depth as in Fig. 5 and transitive, the five gene regions as maf, fasta, fasta+paf, fasta-aln and vcf, and impg graph in windows (index in memory only).
# A = impg 46ffa18, C = shorter entries (IMPGIDX6), CA = C reading the IMPGIDX5 index of A.
# Usage: 18-entry-equal-rest.sh submit (octopus01) | run A|C|CA | compare
set -euxo pipefail
P=/moosefs/guarracino/tmp/impg-paper/hprc-index; EQ=${EQ:-equal}; W=$P/entry28/$EQ-rest; I=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; T=$P/shredtools-env/bin/time
S=/moosefs/guarracino/tmp/impg-paper
log() { echo "[$(date '+%F %T %Z')] $*"; }
case $1 in
submit) mkdir -p $W; for x in A:octopus06 C:octopus07 CA:octopus08; do sbatch --parsable -w ${x#*:} --exclusive -J e28.rest.${x%:*} -o $W/${x%:*}.log --wrap "bash $(realpath $0) run ${x%:*}"; done;;
run) b=$2; declare -A V=([A]=${VA:-46ffa18} [C]=${VC:-short28} [CA]=${VC:-short28}); X=$P/build-${V[$b]}/target/release/impg
  D=/scratch/guarracino/tmp/impg-paper/entry28.$EQ-rest.$b; mkdir -p $D/aln $D/out; log "$b $X $($X --version) $(md5sum < $X) $(hostname)"
  cp $I/{yeast12.fa,yeast12.fa.fai,sub48.fa,sub48.fa.fai} $D/; for f in y12.paf y12.fastga.tpa sub48.paf; do ln -sfn $I/$f $D/aln/$f; done; ln -sfn $P/y12-1aln/y12.fastga.1aln $D/aln/y12.fastga.1aln
  cp $S/quickcheck/input/yeast12.species.tsv $S/sub48-y3/input/sub48.species.tsv $D/
  echo -e "binary\tinput\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb" > $D/time.tsv
  t() { local n=$1 rc=0; shift; $T -f '%e\t%U\t%S\t%M' -o $D/t "$@" || rc=$?; echo -e "$b\t$i\t$n\t$rc\t$(tail -1 $D/t)" >> $D/time.tsv; [ $rc -eq 0 ] || { log "FAILED $b $i $n" >> $W/failed; return $rc; }; }
  for i in y12.paf y12.fastga.tpa y12.fastga.1aln sub48.paf; do
    N=yeast12; [ $i = sub48.paf ] && N=sub48; FA=$D/$N.fa; echo $FA.fai > $D/fai.list
    cd $D/aln; o=$D/out/$i; s=(-a $i -i $i.impg --sequence-files $FA); L=$D/out/$i.log
    if [ $b = C ]; then t index $X index -a $i -i $i.impg -f --sequence-files $FA -t 32 > $L 2>&1; else cp $P/entry28/$EQ/idx/$i.impg .; fi
    head -c 8 $i.impg; stat -c ' %s %n' $i.impg
    t untangle.phr $X untangle "${s[@]}" -w 5000 -n 0 -j 0 --min-result-identity 0.95 -l 3000 --cut-points-output $o.phr.cuts -t 32 > $o.phr.bedpe 2>> $L
    t untangle.auto $X untangle "${s[@]}" -w auto -m 1k -o paf -t 32 > $o.auto.paf 2>> $L
    while IFS=$'\t' read -r h sp; do [ "$sp" = "Saccharomyces cerevisiae" ] || continue
      grep "^$h#" $FA.fai | cut -f1 > $D/q.txt; grep -v "^$h#" $FA.fai | cut -f1 > $D/r.txt
      t untangle.$h $X untangle "${s[@]}" -Q $D/q.txt -R $D/r.txt -w 1k -n 0 -t 32 2>> $L; done < $D/$N.species.tsv > $o.species.bedpe
    t depth.fig5 $X depth "${s[@]}" --window-size 10000 --ref S288C --fai-list $D/fai.list --stats -O $o.depth5 -t 32 >> $L 2>&1
    t depth.x $X depth "${s[@]}" --window-size 10000 -x -m 2 -t 32 > $o.depth.x 2>> $L
    while IFS=$'\t' read -r c a e n x; do for f in maf fasta fasta+paf fasta-aln vcf; do
      t $n.$f $X query "${s[@]}" -r $c:$a-$e -d 10k -o $f --deterministic --force-large-region -O $o.$n.$f -t 32 >> $L 2>&1; done; done < $I/y12.candidates.bed
    log "$i done"; done
  i=graph; awk '/^>/ {k = $1 ~ /#chrV$/} k' $D/yeast12.fa > $D/chrV.fa; grep -c '>' $D/chrV.fa
  t graph $X graph --sequence-files $D/chrV.fa --gfa-engine pggb:50000 -d 10000 --deterministic -g $D/out/graph.chrV.gfa -t 32 > $D/out/graph.log 2>&1
  cd $D/out; for f in $(ls | grep -v '\.log$' | sort); do echo -e "$f\t$(md5sum < $f | cut -c1-32)\t$(wc -l < $f)"; done > $W/$b.md5.tsv; cp $D/time.tsv $W/$b.time.tsv; log "all done";;
compare) cd $W; for b in C CA; do diff <(cut -f1 A.md5.tsv) <(cut -f1 $b.md5.tsv); paste A.md5.tsv $b.md5.tsv | awk -F'\t' -v b=$b '{n++; if ($2 == $5) e++; else print "DIFFERENT", b, $1; r += $3; if ($3 == 0) z = z " " $1} END {print b, "equal", e + 0, "of", n, "outputs,", r, "rows, empty:", z}'; done;;
esac
