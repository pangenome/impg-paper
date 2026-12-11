#!/bin/bash
# Targeted alignments: only the known regions (+-20 kb) of each query haplotype against every haplotype of its panel, with
# FastGA (as impg align: -f21, no filter), FastGA sensitive (-f50 -c50 -i.6), wfmash -p 70 and minimap2 asm20; then impg untangle
# (-w 1k -n 0 and the untangle configurations given as arguments) and 17-opt-grid.py restricted to the pieces, next to the all-pairs
# FastGA untangle of the same panel restricted to the same pieces.
#   tctl: projections of D'Angiolo 2020 Supp. Table 3 on AHL#0 AIE#0 AVB#0 CPG_1a#0 (recall.projection.tsv), panel ctl
#   tais: ais_expected.tsv on AIS#1 AIS#2, panel ais
#   tend: endcalls.tsv on CIH#1 ABA#0, panel end
# Usage: 20-opt-targeted.sh [UNTANGLE_CONFIG...] (w1k always)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
FASTGA=$ROOT/impg-d98a430/target/release/FastGA
export PATH=$ROOT/impg-d98a430/target/release:$PATH   # FastGA calls FAtoGDB, GIXmake and ALNtoPAF through PATH
WFMASH=$ROOT/impg-d98a430/target/release/wfmash
P=$W/opt/panels
O=$W/opt/targeted
mkdir -p $O
UCFG="w1k $*"
log "start: targeted alignments in $O, untangle configurations $UCFG"
declare -A PANEL=([tctl]=ctl [tais]=ais [tend]=end)
declare -A QS=([tctl]="AHL#0 AIE#0 AVB#0 CPG_1a#0" [tais]="AIS#1 AIS#2" [tend]="CIH#1 ABA#0")
for t in tctl tais tend; do
  p=${PANEL[$t]}; D=$O/$t; mkdir -p $D
  cut -f1,2 $P/$p/$p.fa.fai > $D/genome.txt
  case $t in
    tctl) awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {split("AHL#0 AIE#0 AVB#0 CPG_1a#0", qs, " "); for (j in qs) {q=qs[j]; if ($h[q "_contig"] != "NA") print $h[q "_contig"] "\t" $h[q "_start"] "\t" $h[q "_end"]}}' $W/recall.projection.tsv > $D/regions.bed ;;
    tais) tail -n +2 $S/ais_expected.tsv | cut -f1-3 > $D/regions.bed ;;
    tend) tail -n +2 $S/endcalls.tsv | cut -f1-3 > $D/regions.bed ;;
  esac
  sort -k1,1 -k2,2n $D/regions.bed | bedtools slop -i - -g $D/genome.txt -b 20000 | bedtools merge -i - > $D/pieces.bed
  log "$t: $(wc -l < $D/regions.bed) regions, $(wc -l < $D/pieces.bed) pieces after +-20 kb and merge, $(awk '{s+=$3-$2} END{print s}' $D/pieces.bed) bp, haplotypes $(cut -f1 $D/pieces.bed | cut -d'#' -f1,2 | sort -u | tr '\n' ' ')"
  awk '{print $1":"$2+1"-"$3}' $D/pieces.bed > $D/pieces.regions.txt
  samtools faidx $P/$p/$p.fa -r $D/pieces.regions.txt | awk '/^>/{split(substr($0,2),a,":"); split(a[2],b,"-"); print ">" a[1] "_off" b[1]-1; next} {print}' > $D/pieces.fa
  samtools faidx $D/pieces.fa
  [ "$(wc -l < $D/pieces.fa.fai)" = "$(wc -l < $D/pieces.bed)" ]
  ln -sf $P/$p/$p.fa $D/targets.fa; ln -sf $P/$p/$p.fa.fai $D/targets.fa.fai
  for a in fastga fastga_sens wfmash minimap2; do
    A=$D/$a; mkdir -p $A
    case $a in
      fastga)      cmd="$FASTGA -pafx -T$T -P$TMPDIR -f21 $D/pieces.fa $D/targets.fa" ;;
      fastga_sens) cmd="$FASTGA -pafx -T$T -P$TMPDIR -f50 -c50 -i.6 $D/pieces.fa $D/targets.fa" ;;
      wfmash)      cmd="$WFMASH -p 70 -s 1000 -l 3000 -n 30 -Y # -t $T $D/targets.fa $D/pieces.fa" ;;
      minimap2)    cmd="minimap2 -c --eqx -x asm20 -N 100 -p 0.01 --secondary=yes -t $T $D/targets.fa $D/pieces.fa" ;;
    esac
    log "$t $a: $cmd"
    /usr/bin/time -v -o $A/align.time $cmd > $A/raw.paf 2> $A/align.log
    grep -E 'Elapsed|Maximum resident|Exit status' $A/align.time >&2
    # piece coordinates -> contig coordinates; drop records on the query's own haplotype
    awk -F'\t' -v OFS='\t' 'NR==FNR{len[$1]=$2; next} {n=split($1,x,"_off"); off=x[n]; c=substr($1,1,length($1)-length(off)-4); if (!(c in len)) {print "unknown piece " $1 > "/dev/stderr"; exit 1}
      split(c,qh,"#"); split($6,th,"#"); if (qh[1]"#"qh[2]==th[1]"#"th[2]) {self++; next} $1=c; $2=len[c]; $3+=off; $4+=off; print} END{print "dropped " self+0 " records on the query haplotype" > "/dev/stderr"}' \
      $D/targets.fa.fai $A/raw.paf > $A/aln.paf 2> $A/convert.log
    log "$t $a: $(wc -l < $A/raw.paf) raw PAF records, $(wc -l < $A/aln.paf) kept, $(cat $A/convert.log), with cg:Z $(grep -c 'cg:Z' $A/aln.paf)"
    [ -s $A/aln.paf ]
    $IMPG index -a $A/aln.paf -i $A/aln.impg -t $T > $A/index.log 2>&1
    cut -f1,6 $A/aln.paf | tr '\t' '\n' | sort -u > $A/indexed.txt
    for u in $UCFG; do
      args=$(awk -F'\t' -v u=$u '$1==u{print $3}' $S/untangle_configs.tsv)
      [ -n "$args" ]
      U=$A/untangle/$u; mkdir -p $U
      for h in ${QS[$t]}; do
        n=${h/\#/-}
        grep "^$h#" $A/indexed.txt > $U/$n.q.txt
        grep -v "^$h#" $A/indexed.txt > $U/$n.r.txt
        /usr/bin/time -v -o $U/$n.time $IMPG untangle -a $A/aln.paf -i $A/aln.impg --sequence-files $D/targets.fa -Q $U/$n.q.txt -R $U/$n.r.txt $args -n 0 -t $T > $U/$n.bedpe 2> $U/$n.log
        log "$t $a $u $h: $(grep -vc '^#' $U/$n.bedpe) BEDPE rows"
      done
      $PY -I $S/17-opt-grid.py --panel $p --queries "$(tr ' ' ',' <<< "${QS[$t]}")" --mask $D/pieces.bed --untangle $U --untangle-name $u --species $P/$p/$p.species.tsv \
        --fai $P/$p/$p.fa.fai --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --out $O/grid.$t.$a.$u.tsv 2> $U/grid.log
    done
  done
  for u in $UCFG; do
    $PY -I $S/17-opt-grid.py --panel $p --queries "$(tr ' ' ',' <<< "${QS[$t]}")" --mask $D/pieces.bed --untangle $W/opt/untangle/$p/$u/untangle --untangle-name $u --species $P/$p/$p.species.tsv \
      --fai $P/$p/$p.fa.fai --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --out $O/grid.$t.allpairs.$u.tsv 2> $D/grid.allpairs.$u.log
  done
done
log "end"
