#!/usr/bin/env bash
# Holdout of the FastGA filter (user 2026-12-18): 32-fair.sh's COSIGT steps and impg graph path on tux nodes, 326 CMRG regions,
# the 10 holdout samples (53-holdout-reads.sh, impg recruit reads) and the 5 pilot samples (COSIGT's recruited reads of the pilot).
# Tools: cosigt (COSIGT 4b345e6 steps as 32-fair.sh, its containers unpacked to sandboxes for Singularity 2.6), impgd (FastGA default),
# impgfm1k (--min-map-length 1k), impgfmk (--min-map-length 1k --min-match-len 101), impgw (wfmash, fair-run flags); every impg query
# with --deterministic. impg = pangenome/impg main at L/impg.commit, run in the Ubuntu 24.04 sandbox of the pilot tux runs.
# Phases: graph (index per chromosome, then per region the sample-independent steps up to the bwa-mem2 index), sample (per region,
# every sample: bwa-mem2, gfainject, coverage, genotype). Layout: 2 runners per node, one per socket (24-39,72-87 and 0-15,48-63),
# 4 jobs x 8 threads each; the runners of a tool share the job list (mkdir claim), each job logs its CPUs.
# COSIGT's bwa-mem2 launcher picks the avx512bw binary on the tux CPUs (AMD EPYC 9274F) and it stops there ("verify that both the operating
# system and the processor support"), so COSIGT steps call the container's avx2 binary, the same file (md5 5c683083) as the impg path's.
# Every step runs under GNU time (tux05: a wait4 timer with the same 4 numbers) into L/run/steps/TOOL.KEY.KIND.tsv:
# tool, key, sample, step, exit, wall s, user s, sys s, peak RSS KiB.
# Rerun with impg #461 (user 2026-12-20, 81-rerun461.sh): RUN (output dir), IMPGB (impg wrapper), IMPGC (commit file), SAMPLES_ONLY,
# DET (default --deterministic; "" = Hogwild sort as the fair run), tools impgwk (wfmash + --min-match-len 101) and syng; packs kept (gzip).
# Rerun with impg #464 (89-rerun464.sh): COSGAF=1 gives the read GAF to genotype cos (edge features, the default with a GAF).
# Usage: 54-holdout-run.sh run TOOL CPUS PHASE   (PHASE = graph | sample)
#        54-holdout-run.sh job TOOL KIND KEY     (KIND = index | graph | sample; called by run)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=${HOLDOUT_L:-/scratch/guarracino/tmp/impg-paper/holdout}; W=$L/in; R=$W/cosigt-run/results; RES=$L/scripts/resources; PART=$W/partitions; BED=${REGIONS_BED:-$RES/cmrgs_refined.hprcy1.bed}   # HOLDOUT_L, REGIONS_BED, PILOT_SAMPLES: SV benchmark (95-sv-run.sh)
FA=${RUN:-$L/run}; B=${IMPGB:-$L/wrap/impg}; XB=$L/wrap/bwa-mem2; XG=$L/wrap/gfainject; CSMK=$W/cosigt_smk; T=8; NJ=4
FLAG=$R/metadata/flagger/flagger_blacklist.bed; PX='grch38#1#'
PILOT=${PILOT_SAMPLES-"HG00438 HG00621 HG00673 HG00733 HG00735"}; HOLD=$(cat "$L/samples.txt"); SAMPLES=${SAMPLES_ONLY:-"$PILOT $HOLD"}; IMPGC=${IMPGC:-$L/impg.commit}; DET=${DET---deterministic}
img() { echo "$L/sandbox/$1"; }
IMPG03=$(img 469a7c6e995f07af22004e073cba0d4d); BEDT=$(img 8613091c5a56028d920661e4cca4248b); PGGB=$(img 31c0f2aadef9399988ce21106c75d8a8)
ODGI=$(img 0e337caa17af96219156ee4b1ba6847f); PANP=$(img ec62fef5627f396a3977745ecc7a5e05); RENV=$(img c1b4ea4c06154a066163ddf71077e600)
BWA=$(img 4d9857c95df2fc38b7fb5cb19dfa44be); CBWA=/opt/bwa-mem2-2.2.1_x64-linux/bwa-mem2.avx2; GFI=$(img 1655442057f25b4c19bee3ecfa4e4b76); GAFP=$(img 36af7b39399e1547e8f9d9d3f88a9754); COS=$(img 0cf15af56abe0fe13162f167347f4640)
# tm FILE CMD...: GNU time -f '%e\t%U\t%S\t%M' -o FILE, or on hosts without it (tux05, Debian 11) wait4 of the child, same numbers
tm() { local o=$1; shift
  if [ -x /usr/bin/time ]; then /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$o" "$@"
  else python3 -I -c 'import os, sys, time
o, cmd = sys.argv[1], sys.argv[2:]; t = time.time(); p = os.fork()
if p == 0: os.execvp(cmd[0], cmd)
_, st, ru = os.wait4(p, 0); open(o, "w").write(f"{time.time() - t:.2f}\t{ru.ru_utime:.2f}\t{ru.ru_stime:.2f}\t{ru.ru_maxrss}\n"); sys.exit(os.waitstatus_to_exitcode(st))' "$o" "$@"; fi; }
# step SAMPLE NAME SANDBOX|- COMMAND: runs COMMAND (in the COSIGT sandbox, or on the host with -) under the timer
step() {
  local s=$1 n=$2 im=$3 rc=0; local f=$OUT/.$s.$n.sh tf=$OUT/.$s.$n.time
  printf 'set -euo pipefail\n%s\n' "$4" > "$f"
  if [ "$im" = - ]; then tm "$tf" bash "$f" || rc=$?
  else (cd "$CSMK"; tm "$tf" singularity -s exec -H "$CSMK" -B /scratch -e "$im" bash "$f") || rc=$?; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TOOL" "$KEY" "$s" "$n" "$rc" "$(tail -1 "$tf")" >> "$TAB"
  log "$TOOL $KEY $s $n: exit $rc, wall/user/sys/RSS $(tail -1 "$tf" | tr '\t' ' ')"; rm -f "$f" "$tf"; return "$rc"
}
# bwa-mem2 with COSIGT's retry: -c 500, halved on each failure down to 50, 3 retries
bwa_retry() { local s=$1 im=$2 cmd=$3 c; for c in 500 250 125 62; do step "$s" "bwa.c$c" "$im" "${cmd//@C@/$c}" && return 0; done; return 1; }
# reads of sample $1 in region $r: COSIGT's pilot recruitment, or impg recruit for the holdout samples
reads() { case " $PILOT " in *" $1 "*) echo "$R/samtools/fasta/$1/$C/$r/$r.mapped.fasta.gz $R/kfilt/$1/$C/$r/$r.unmapped.fasta.gz";; *) echo "$W/recruit/$1/$r.mapped.fa.gz $W/recruit/$1/$r.unmapped.fa.gz";; esac; }
MODE=$1; TOOL=$2
if [ "$MODE" = run ]; then
  CPUS=$3; PHASE=$4; FL=$FA/logs/$TOOL.$PHASE.${CPUS//,/_}.failed.tsv; mkdir -p "$FA/logs/$TOOL" "$FA/steps" "$FA/$TOOL"; : > "$FL"
  log "start holdout $PHASE $TOOL on $(hostname -s): cores $CPUS ($(taskset -c "$CPUS" nproc) CPUs), $NJ jobs x $T threads, impg $($B --version) $(cat "$IMPGC"), sort ${DET:-hogwild}, samples $SAMPLES"
  job() { taskset -c "$CPUS" xargs -P "$NJ" -I{} bash -c 'bash "'"$S0"'/54-holdout-run.sh" job '"$TOOL $1"' {} > "'"$FA/logs/$TOOL"'/{}.'"$1.${CPUS//,/_}"'.log" 2>&1 || echo -e "{}\t$?" >> "'"$FL"'"'; }
  REGS=$(awk '{print $3 - $2, $1 "_" $2 "_" $3}' "$BED" | sort -k1,1nr | cut -d' ' -f2)   # largest first
  if [ "$PHASE" = graph ]; then
    if [ "$TOOL" = syng ]; then cut -f1 "$BED" | sort -uV | job graph
    else cut -f1 "$BED" | sort -uV | job index; echo "$REGS" | job graph; fi
  else
    for s in $HOLD; do while [ ! -s "$W/recruit/$s.done" ]; do log "waiting for the reads of $s ($W/recruit/$s.done)"; sleep 120; done; done
    if [ "$TOOL" = syng ]; then cut -f1 "$BED" | sort -uV | job sample; else echo "$REGS" | job sample; fi
  fi
  nf=$(wc -l < "$FL"); log "end holdout $PHASE $TOOL: $nf failed jobs"; [ "$nf" -eq 0 ]; exit 0
fi
KIND=$3; KEY=$4; C=${KEY%%_*}; OUT=$FA/$TOOL/$KEY; TAB=$FA/steps/$TOOL.$KEY.$KIND.tsv; PAF=$R/minimap2/$C/$C.paf.gz
if [ "$KIND" = sample ]; then
  [ ! -s "$OUT/done" ] || { log "$TOOL $KEY samples done before, kept"; exit 0; }
  while [ ! -s "$OUT/graph.done" ]; do
    ! grep -qs "^$KEY	" "$FA"/logs/$TOOL.graph.*.failed.tsv || { log "$TOOL $KEY: its graph job failed"; exit 1; }
    log "$TOOL $KEY: waiting for its graph phase"; sleep 30; done
  mkdir "$OUT/sample.claim" 2> /dev/null || { log "$TOOL $KEY samples started by another runner, skipped"; exit 0; }
else
  [ ! -s "$OUT/graph.done" ] && [ ! -s "$OUT/done" ] || { log "$TOOL $KEY done before, kept"; exit 0; }
  mkdir "$OUT" 2> /dev/null || { log "$TOOL $KEY started by another runner, skipped"; exit 0; }
  [ "$KIND" = index ] || [ "$TOOL" = syng ] || while [ ! -s "$FA/$TOOL/$C/done" ]; do log "$TOOL $KEY: waiting for the $C index"; sleep 10; done
fi
: > "$TAB"
log "start $TOOL $KIND $KEY: $T threads, CPUs $(taskset -cp $$ | sed 's/.*: //')"
case $TOOL.$KIND in
cosigt.index) step - impg_index "$IMPG03" "impg index -p $PAF -i $OUT/$C.paf.gz.impg -f"; echo 0 > "$OUT/done";;
impg*.index) step - impg_index - "$B index -a $PAF -i $OUT/$C.impg -t $T"; echo 0 > "$OUT/done";;
cosigt.graph)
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
  step - bwa_index "$BWA" "$CBWA index -p $O/idx/$r.fasta.gz $O/$r.fasta.gz"
  echo 0 > "$O/graph.done";;
cosigt.sample)
  r=$KEY; O=$OUT
  for s in $SAMPLES; do
    mkdir -p "$O/$s/$r"
    bwa_retry "$s" "$BWA" "cat $(reads $s) | $CBWA mem -t $T -p -h 10000 -c @C@ $O/idx/$r.fasta.gz /dev/stdin | samtools sort -@ $T -T $O/$s/$r | samtools view -T $O/$r.fasta.gz -C -o $O/$s/$r.realigned.cram --write-index"
    step "$s" gfainject "$GFI" "samtools view $O/$s/$r.realigned.cram | gfainject --gfa $O/view/$r.gfa.gz --sam - --alt-hits 10000 | gzip > $O/$s/$r.gaf.gz"
    step "$s" gafpack "$GAFP" "gafpack --gfa $O/view/$r.gfa.gz --gaf $O/$s/$r.gaf.gz --len-scale --weight-queries | gzip > $O/$s/$r.gafpack.gz"
    step "$s" cosigt "$COS" "cosigt -p $O/paths/$r.tsv.gz -g $O/$s/$r.gafpack.gz -c $O/cluster/$r.clusters.json -o $O/$s/$r -i $s --ploidy 2 -m $O/paths/$r.mask.tsv"
    log "$r $s: call $(sed -n 2p "$O/$s/$r/$r.cosigt_genotype.tsv" | cut -f1-4), GAF $(zcat "$O/$s/$r.gaf.gz" | wc -l) records"
    rm -f "$O/$s/$r.realigned.cram" "$O/$s/$r.realigned.cram.crai" "$O/$s/$r.gaf.gz" "$O/$s/$r.gafpack.gz"   # temp() in COSIGT
  done
  rm -f "$O"/idx/*; echo 0 > "$O/done";;
impg*.graph)
  r=$KEY; O=$OUT; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; cd "$O"
  # COSIGT's region filter inside impg query (impg #447); impgw: wfmash with PGGB's wfmash settings where impg has flags (32-fair.sh impgw)
  case $TOOL in impgd) WF="";; impgfm1k) WF="--min-map-length 1k";; impgfmk) WF="--min-map-length 1k --min-match-len 101";;
    impgwk) WF="--wfmash --map-pct-identity 90 --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter --min-match-len 101";;
    impgw) WF="--wfmash --map-pct-identity 90 --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter";; *) log "unknown impg tool $TOOL"; exit 1;; esac
  WF="$WF $DET"
  step - query - "$B query -a $PAF -i $FA/$TOOL/$C/$C.impg -r '${PX}$C:$ST-$EN' $WF --no-merge --exclude-bed $FLAG --pair-merge 200000 --span-flanks 1000 --sequence-files $PART/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $O/g.gfa -t $T -v 1 > $O/query.log 2>&1"
  step - paths - "python3 -I $S0/gfa_paths.py $O/g.gfa > $O/paths.fa"
  log "$r: $(grep -c '^S' g.gfa) nodes, $(grep -c '^P' g.gfa) paths, graph md5 $(md5sum < g.gfa | cut -c1-8)"
  step - bwa_index - "$XB index -p $O/paths.fa $O/paths.fa"
  echo 0 > "$O/graph.done";;
impg*.sample)
  r=$KEY; O=$OUT; cd "$O"
  for s in $SAMPLES; do
    bwa_retry "$s" - "zcat $(reads $s) | $XB mem -t $T -p -h 10000 -c @C@ $O/paths.fa /dev/stdin 2> $O/$s.bwa.log | $XG --gfa $O/g.gfa --sam - --alt-hits 10000 > $O/$s.gaf 2> $O/$s.gfainject.log"
    step "$s" project - "$B project --gfa $O/g.gfa --gaf $O/$s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $O/$s.pack.tsv -t $T > $O/$s.project.log 2>&1"
    step "$s" cos - "$B genotype cos --graph $O/g.gfa -p $O/$s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized ${COSGAF:+--gaf $O/$s.gaf} -t $T > $O/$s.cos.tsv 2> $O/$s.cos.log"
    log "$r $s: $(wc -l < "$s.gaf") GAF records, call $(grep -v '^#' "$s.cos.tsv" | head -1 | cut -f1-9); $(grep -h 'node mask' "$s.cos.log" | tail -1)"
    rm "$s.gaf"; gzip -1 "$s.pack.tsv"
  done
  rm -f paths.fa.*; echo 0 > "$O/done";;
syng.graph)
  # one SYNG index per chromosome: the 77 haplotype sequences of the partition plus GRCh38 (as 32-fair.sh syng)
  cd "$OUT"; step - syng_index - "cat $PART/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz > $OUT/panel.fa.gz && $B syng -f $OUT/panel.fa.gz -o $OUT/panel -t $T -v 1 > $OUT/syng.log 2>&1"
  rm panel.fa.gz; echo 0 > "$OUT/graph.done";;
syng.sample)
  # 32-fair.sh syng: the sample's reads of the chromosome's regions, each read once; GAF and pack kept for rescoring (gzip GAF after infer)
  cd "$OUT"; awk -v c="$C" -v OFS='\t' '$1 == c {print "grch38#1#" $1, $2, $3, $1 "_" $2 "_" $3}' "$BED" > targets.bed
  for s in $SAMPLES; do
    while read -r g st en r; do reads "$s"; done < targets.bed | tr ' ' '\n' > "$s.reads.list"
    step "$s" reads - "xargs zcat < $OUT/$s.reads.list | awk '/^>/ {h = \$0; next} {k = h \"\t\" \$0; if (!(k in seen)) {seen[k] = 1; print h; print \$0}}' > $OUT/$s.fa"
    step "$s" map_pack - "$B map -a $OUT/panel -q $OUT/$s.fa -o pack -O $OUT/$s.pack -t $T > $OUT/$s.map.pack.log 2>&1"
    step "$s" map_gaf - "$B map -a $OUT/panel -q $OUT/$s.fa -o gaf -O $OUT/$s.gaf -t $T > $OUT/$s.map.gaf.log 2>&1"
    step "$s" infer - "$B genotype-infer -a $OUT/panel -p $OUT/$s.pack --gaf $OUT/$s.gaf --target-bed $OUT/targets.bed --ploidy 2 --stitch none --sequence-files $PART/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -t $T -O $OUT/$s.default.calls.tsv > $OUT/$s.infer.log 2>&1"
    log "$C $s: $(grep -c '^>' "$s.fa") reads, $(grep -vc '^#' "$s.default.calls.tsv") call rows, $(grep -c NO_CALL "$s.default.calls.tsv" || [ $? = 1 ]) NO_CALL"
    rm "$s.fa"
  done
  echo 0 > "$OUT/done";;
*) log "unknown $TOOL.$KIND"; exit 1;;
esac
log "end $TOOL $KIND $KEY"
