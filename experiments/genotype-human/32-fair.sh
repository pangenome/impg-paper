#!/usr/bin/env bash
# Fair comparison (user 2026-12-18): COSIGT 4b345e6 steps, the impg graph path and the impg SYNG path (impg main, FA/impg-target),
# 5 pilot samples x 326 CMRG regions, lambda01. Every job runs with T=8 threads, 4 jobs at a time per tool, each tool pinned to its
# own 16 physical cores of NUMA node 1 plus their SMT siblings (impg and SYNG 96-111,224-239, COSIGT 112-127,240-255).
# COSIGT commands are the resolved commands of its rules (cosigt-run/time.genotype.calls.tsv.cmd), with the thread options set to T.
# Every step runs under GNU time into FA/steps/TOOL.KEY.tsv: tool, key, sample, step, exit, wall s, user s, sys s, peak RSS KiB.
# Shared inputs, not timed here: COSIGT's minimap2 PAFs and recruited reads (cosigt-run).
# Usage: 32-fair.sh run TOOL CORES   (TOOL = cosigt | impg | impgd (impg --deterministic) | impgw, impgwk, impgwp, impgwb (wfmash variants) | impgf* (FastGA variants, 40-fastga-variants.sh) | syng)
#        32-fair.sh job TOOL KIND KEY (one job, KIND = index | region | chr; called by run)
# Several runners of one tool on different cores share the job list (34-fair-extra.sh); each job logs its CPUs.
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
if [ -n "${FAIR_TUX:-}" ]; then   # tux nodes (Debian 11, no apptainer): lambda01's impg, bwa-mem2 and gfainject in an Ubuntu 24.04 Singularity sandbox (FAIR_TUX/wrap)
  export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
  W=$FAIR_TUX/in; RES=$W/scripts/resources; PART=$W/partitions; PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"; CS=-
  FA=$FAIR_TUX/fair; B=$FAIR_TUX/wrap/impg; XB=$FAIR_TUX/wrap/bwa-mem2; XG=$FAIR_TUX/wrap/gfainject
else
  source "$S0/config.sh"; FA=$W/fair; B=$FA/impg-target/release/impg
fi
R=$W/cosigt-run/results; CSMK=$W/cosigt/cosigt_smk; T=8; NJ=4
FLAG=$R/metadata/flagger/flagger_blacklist.bed; PX='grch38#1#'
img() { echo "$CS/$1.simg"; }
IMPG03=$(img 469a7c6e995f07af22004e073cba0d4d); BEDT=$(img 8613091c5a56028d920661e4cca4248b); PGGB=$(img 31c0f2aadef9399988ce21106c75d8a8)
ODGI=$(img 0e337caa17af96219156ee4b1ba6847f); PANP=$(img ec62fef5627f396a3977745ecc7a5e05); RENV=$(img c1b4ea4c06154a066163ddf71077e600)
BWA=$(img 4d9857c95df2fc38b7fb5cb19dfa44be); GFI=$(img 1655442057f25b4c19bee3ecfa4e4b76); GAFP=$(img 36af7b39399e1547e8f9d9d3f88a9754); COS=$(img 0cf15af56abe0fe13162f167347f4640)
# step SAMPLE NAME IMAGE|- COMMAND: runs COMMAND (in IMAGE as COSIGT runs it, or on the host with -) under GNU time
step() {
  local s=$1 n=$2 im=$3 rc=0; local f=$OUT/.$s.$n.sh tf=$OUT/.$s.$n.time
  printf 'set -euo pipefail\n%s\n' "$4" > "$f"
  if [ "$im" = - ]; then /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" bash "$f" || rc=$?
  else (cd "$CSMK"; /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" apptainer exec --home "$CSMK" -B "$W" -e "$im" bash "$f") || rc=$?; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TOOL" "$KEY" "$s" "$n" "$rc" "$(tail -1 "$tf")" >> "$TAB"
  log "$TOOL $KEY $s $n: exit $rc, wall/user/sys/RSS $(tail -1 "$tf" | tr '\t' ' ')"; rm -f "$f" "$tf"; return "$rc"
}
# bwa-mem2 with COSIGT's retry: -c 500, halved on each failure down to 50, 3 retries
bwa_retry() { local s=$1 im=$2 cmd=$3 c; for c in 500 250 125 62; do step "$s" "bwa.c$c" "$im" "${cmd//@C@/$c}" && return 0; done; return 1; }
reads() { echo "$R/samtools/fasta/$1/$C/$r/$r.mapped.fasta.gz $R/kfilt/$1/$C/$r/$r.unmapped.fasta.gz"; }
MODE=$1; TOOL=$2
if [ "$MODE" = run ]; then
  CPUS=$3; FL=$FA/logs/$TOOL.${CPUS//,/_}.failed.tsv; mkdir -p "$FA/logs/$TOOL" "$FA/steps" "$FA/$TOOL"; : > "$FL"
  log "start fair run $TOOL: cores $CPUS ($(taskset -c "$CPUS" nproc) CPUs), $NJ jobs x $T threads, impg $($B --version) $(cat "$FA/impg.commit"), samples $PILOT"
  job() { taskset -c "$CPUS" xargs -P "$NJ" -I{} bash -c 'bash "'"$S0"'/32-fair.sh" job '"$TOOL $1"' {} > "'"$FA/logs/$TOOL"'/{}.'"${CPUS//,/_}"'.log" 2>&1 || echo -e "{}\t$?" >> "'"$FL"'"'; }
  CHRS=$(cut -f1 "$RES/cmrgs_refined.hprcy1.bed" | sort -uV)
  if [ "$TOOL" = syng ]; then echo "$CHRS" | job chr
  else
    echo "$CHRS" | job index
    awk '{print $3 - $2, $1 "_" $2 "_" $3}' "$RES/cmrgs_refined.hprcy1.bed" | sort -k1,1nr | cut -d' ' -f2 | job region   # largest first
  fi
  nf=$(wc -l < "$FL"); log "end fair run $TOOL: $nf failed jobs"; [ "$nf" -eq 0 ]; exit 0
fi
KIND=$3; KEY=$4; C=${KEY%%_*}; OUT=$FA/$TOOL/$KEY; TAB=$FA/steps/$TOOL.$KEY.tsv
[ ! -s "$OUT/done" ] || { log "$TOOL $KEY done before, kept"; exit 0; }
# mkdir is the claim: a second runner on other cores (34-fair-extra.sh) skips jobs that another runner started
mkdir "$OUT" 2> /dev/null || { log "$TOOL $KEY started by another runner, skipped"; exit 0; }
: > "$TAB"; PAF=$R/minimap2/$C/$C.paf.gz
log "start $TOOL $KIND $KEY: $T threads, CPUs $(taskset -cp $$ | sed 's/.*: //')"
case $TOOL.$KIND in
cosigt.index) step - impg_index "$IMPG03" "impg index -p $PAF -i $OUT/$C.paf.gz.impg -f";;
impg.index|impgd.index|impgw*.index|impgf*.index) step - impg_index - "$B index -a $PAF -i $OUT/$C.impg -t $T";;
cosigt.region)
  r=$KEY; O=$OUT; I=$FA/cosigt/$C/$C.paf.gz.impg; mkdir -p "$O"/{view,paths,panplexity,dissim,cluster,idx,tmp}
  step - region "$IMPG03" "impg query -p $PAF -i $I -b <(awk -v var='$PX' '{print var\$1,\$2,\$3}' OFS='\t' $R/metadata/regions/$C/$r.bed) | gzip > $O/$r.bedpe.gz
bedtools intersect -a $O/$r.bedpe.gz -b $FLAG -v -wa | bedtools sort -i - | gzip > $O/$r.noblck.bedpe.gz
zcat $O/$r.noblck.bedpe.gz | bash workflow/scripts/bedpe_merge_filter.sh - 200000 $r 1000 | gzip > $O/$r.filtered.bedpe.gz"
  step - reference_bed "$BEDT" "zcat $O/$r.filtered.bedpe.gz | cut -f 4-6 | bedtools sort -i - | bedtools merge -i - | sed 's/#/\t/g' | rev | cut -f 1-3 | rev | gzip > $O/$r.ref.bed.gz"
  step - getfasta "$BEDT" "bedtools getfasta -fi $PART/$C.fa.gz -bed $O/$r.filtered.bedpe.gz | bgzip -c > $O/$r.fasta.gz
bedtools getfasta -fi $R/minimap2/$C/$C.fasta.gz -bed <(zcat $O/$r.ref.bed.gz | awk -v var='$PX' '{print var\$1,\$2,\$3}' OFS='\t') | bgzip -c >> $O/$r.fasta.gz
samtools faidx $O/$r.fasta.gz"
  e1=0; cmp -s <(zcat "$O/$r.filtered.bedpe.gz") <(zcat "$R/impg/$C/$r/$r.noblck.merged.filtered.bedpe.gz") || e1=$?
  e2=0; cmp -s <(zcat "$O/$r.fasta.gz") <(zcat "$R/bedtools/getfasta/$C/$r/$r.fasta.gz") || e2=$?
  printf '%s\t%s\t%s\n' "$r" "$e1" "$e2" > "$O/check.tsv"; log "$r: filtered BEDPE equal to cosigt-run: exit $e1, FASTA equal: exit $e2 (0 = identical)"
  fl=$(awk '{n++; if (m == "" || $2 < m) m = $2} END {s = ""; if (m <= 1000) {v = int(m / 100) * 100; if (v < 100) v = m; if (v > 0) s = "-s " v} else if (m <= 5000) s = "-s 1000"; if (n > 50) s = s " -x auto"; print s}' "$O/$r.fasta.gz.fai")
  log "$r: $(wc -l < "$O/$r.fasta.gz.fai") sequences, pggb flags -c 2 -k 101 $fl"
  step - pggb "$PGGB" "pggb -i $O/$r.fasta.gz -o $O/pggb -t $T -D $O/tmp -n \$(wc -l < $O/$r.fasta.gz.fai) -c 2 -k 101 $fl && odgi paths -i $O/pggb/*smooth.final.og -L | grep '$PX' > $O/pggb/ref_path.txt && odgi sort -i $O/pggb/*smooth.final.og -Y -H $O/pggb/ref_path.txt -o $O/$r.og -C $O/tmp && rm $O/pggb/ref_path.txt
rm -rf $O/tmp"
  step - odgi_utils "$ODGI" "odgi view -i $O/$r.og -g | gzip > $O/view/$r.gfa.gz
zgrep '^S' $O/view/$r.gfa.gz | awk '{print(\"node.\"\$2,length(\$3))}' OFS='\t' > $O/view/$r.node.length.tsv
odgi paths -i $O/$r.og -H | cut -f 1,4- | gzip > $O/paths/$r.tsv.gz"
  step - panplexity "$PANP" "panplexity --input-gfa $O/view/$r.gfa.gz -t auto -k 16 -w 100 -d 100 --complexity linguistic -m $O/panplexity/$r.mask.tsv --threads $T"
  step - filter_nodes "$RENV" "Rscript workflow/scripts/coverage_outliers.r $O/paths/$r.tsv.gz $O/paths/$r $O/view/$r.node.length.tsv $O/panplexity/$r.mask.tsv"
  step - dissimilarity "$ODGI" "odgi similarity -i $O/$r.og --all --distances | gzip > $O/dissim/$r.tsv.gz"
  step - clusters "$RENV" "Rscript workflow/scripts/cluster.r $O/dissim/$r.tsv.gz $O/cluster/$r.clusters.json --similarity-threshold automatic --levels 1 --eps-selection quality --eps-min 0 --eps-max 0.3 --eps-step 0.01 --score-use-dbcv true --dbcv-dim 2 --low-diversity-mpd-norm 0.05 --giant-cluster-fraction 0.85 --small-cluster-size 2 --ambiguous-eps-ratio 1.25 --plot-clusters false --plot-label-max-cluster-size 1 --plot-width 8 --plot-height 6"
  step - bwa_index "$BWA" "bwa-mem2 index -p $O/idx/$r.fasta.gz $O/$r.fasta.gz"
  for s in $PILOT; do
    mkdir -p "$O/$s/$r"
    bwa_retry "$s" "$BWA" "cat $(reads $s) | bwa-mem2 mem -t $T -p -h 10000 -c @C@ $O/idx/$r.fasta.gz /dev/stdin | samtools sort -@ $T -T $O/$s/$r | samtools view -T $O/$r.fasta.gz -C -o $O/$s/$r.realigned.cram --write-index"
    step "$s" gfainject "$GFI" "samtools view $O/$s/$r.realigned.cram | gfainject --gfa $O/view/$r.gfa.gz --sam - --alt-hits 10000 | gzip > $O/$s/$r.gaf.gz"
    step "$s" gafpack "$GAFP" "gafpack --gfa $O/view/$r.gfa.gz --gaf $O/$s/$r.gaf.gz --len-scale --weight-queries | gzip > $O/$s/$r.gafpack.gz"
    step "$s" cosigt "$COS" "cosigt -p $O/paths/$r.tsv.gz -g $O/$s/$r.gafpack.gz -c $O/cluster/$r.clusters.json -o $O/$s/$r -i $s --ploidy 2 -m $O/paths/$r.mask.tsv"
    log "$r $s: call $(sed -n 2p "$O/$s/$r/$r.cosigt_genotype.tsv" | cut -f1-4), GAF $(zcat "$O/$s/$r.gaf.gz" | wc -l) records"
    rm -f "$O/$s/$r.realigned.cram" "$O/$s/$r.realigned.cram.crai" "$O/$s/$r.gaf.gz" "$O/$s/$r.gafpack.gz"   # temp() in COSIGT
  done
  rm -f "$O"/idx/*;;
impg.region|impgd.region|impgw*.region|impgf*.region)
  r=$KEY; O=$OUT; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; cd "$O"
  # COSIGT's region filter inside impg query (impg #447): Flagger blacklist, 200 kb pair merge, 1 kb flank filter
  # impgw: wfmash instead of the default FastGA, PGGB's wfmash settings where impg has flags (as experiments/graph-cost/02-run.sh)
  WF=""; [ "$TOOL" = impg ] || [ "$TOOL" = impgd ] || [ "${TOOL#impgf}" != "$TOOL" ] || WF="--wfmash --map-pct-identity 90 --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter"
  # impgwk, impgwp, impgwb: PGGB's seqwish -k 101 (COSIGT), PGGB's asm20 POA scores, both (impg defaults 23 and 2,4,6,2,24,1)
  # impgd: FastGA as impg, fixed-order path SGD in the graph sort (user 2026-12-18)
  # impgf*: FastGA (default aligner) with one sweepga filter or seqwish setting changed (40-fastga-variants.sh)
  case $TOOL in impgd) WF="--deterministic";; impgfn) WF="--no-filter";; impgf22) WF="--num-mappings 2:2";; impgfk) WF="--min-match-len 101";; impgff4) WF="--fastga-frequency 4";; impgfnk) WF="--no-filter --min-match-len 101";; impgfm1k) WF="--min-map-length 1k";; impgfm5k) WF="--min-map-length 5k";; impgfmk) WF="--min-map-length 1k --min-match-len 101";; impgwk) WF="$WF --min-match-len 101";; impgwp) WF="$WF --poa-scoring 1,4,6,2,26,1";; impgwb) WF="$WF --min-match-len 101 --poa-scoring 1,4,6,2,26,1";; esac
  step - query - "$B query -a $PAF -i $FA/$TOOL/$C/$C.impg -r '${PX}$C:$ST-$EN' $WF --no-merge --exclude-bed $FLAG --pair-merge 200000 --span-flanks 1000 --sequence-files $PART/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $O/g.gfa -t $T -v 1 > $O/query.log 2>&1"
  step - paths - "python3 -I $S0/gfa_paths.py $O/g.gfa > $O/paths.fa"
  log "$r: $(grep -c '^S' g.gfa) nodes, $(grep -c '^P' g.gfa) paths"
  if [ -n "${FAIR_TUX:-}" ]; then step - bwa_index - "$XB index -p $O/paths.fa $O/paths.fa"
  else step - bwa_index "$BWA" "bwa-mem2 index -p $O/paths.fa $O/paths.fa"; XB="apptainer exec -B $W -e $BWA bwa-mem2"; XG="apptainer exec -B $W -e $GFI gfainject"; fi
  for s in $PILOT; do
    bwa_retry "$s" - "zcat $(reads $s) | $XB mem -t $T -p -h 10000 -c @C@ $O/paths.fa /dev/stdin 2> $O/$s.bwa.log | $XG --gfa $O/g.gfa --sam - --alt-hits 10000 > $O/$s.gaf 2> $O/$s.gfainject.log"
    step "$s" project - "$B project --gfa $O/g.gfa --gaf $O/$s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $O/$s.pack.tsv -t $T > $O/$s.project.log 2>&1"
    step "$s" cos - "$B genotype cos --graph $O/g.gfa -p $O/$s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t $T > $O/$s.cos.tsv 2> $O/$s.cos.log"
    log "$r $s: $(wc -l < "$s.gaf") GAF records, call $(grep -v '^#' "$s.cos.tsv" | head -1 | cut -f1-9); $(grep -h 'node mask' "$s.cos.log" | tail -1)"
    rm "$s.gaf" "$s.pack.tsv"
  done
  rm -f paths.fa.*;;
syng.chr)
  cd "$OUT"
  awk -v c="$C" -v OFS='\t' '$1 == c {print "grch38#1#" $1, $2, $3, $1 "_" $2 "_" $3}' "$RES/cmrgs_refined.hprcy1.bed" > targets.bed
  step - panel - "samtools faidx $REF $C | sed '1 s/^.*\$/>${PX}$C/' | bgzip -c > $OUT/grch38.fa.gz && samtools faidx $OUT/grch38.fa.gz && cat $PART/$C.fa.gz $OUT/grch38.fa.gz > $OUT/panel.fa.gz"
  step - syng_index - "$B syng -f $OUT/panel.fa.gz -o $OUT/panel -t $T -v 1 > $OUT/syng.log 2>&1"
  rm panel.fa.gz
  for s in $PILOT; do
    while read -r g st en r; do reads "$s"; done < targets.bed | tr ' ' '\n' > "$s.reads.list"
    # each read once (identical header and sequence) across the overlapping regions of the chromosome
    step "$s" reads - "xargs zcat < $OUT/$s.reads.list | awk '/^>/ {h = \$0; next} {k = h \"\t\" \$0; if (!(k in seen)) {seen[k] = 1; print h; print \$0}}' > $OUT/$s.fa"
    step "$s" map_pack - "$B map -a $OUT/panel -q $OUT/$s.fa -o pack -O $OUT/$s.pack -t $T > $OUT/$s.map.pack.log 2>&1"
    step "$s" map_gaf - "$B map -a $OUT/panel -q $OUT/$s.fa -o gaf -O $OUT/$s.gaf -t $T > $OUT/$s.map.gaf.log 2>&1"
    step "$s" infer - "$B genotype-infer -a $OUT/panel -p $OUT/$s.pack --gaf $OUT/$s.gaf --target-bed $OUT/targets.bed --ploidy 2 --stitch none --sequence-files $PART/$C.fa.gz $OUT/grch38.fa.gz -t $T -O $OUT/$s.default.calls.tsv > $OUT/$s.infer.log 2>&1"
    log "$C $s: $(grep -c '^>' "$s.fa") reads, $(grep -vc '^#' "$s.default.calls.tsv") call rows, $(grep -c NO_CALL "$s.default.calls.tsv" || [ $? = 1 ]) NO_CALL"
    rm "$s.fa" "$s.gaf"
  done;;
*) log "unknown $TOOL.$KIND"; exit 1;;
esac
echo 0 > "$OUT/done"; log "end $TOOL $KIND $KEY"
