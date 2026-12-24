#!/usr/bin/env bash
# Leave-all-out tests cmrg-new and sv-new, and low-coverage tests cmrg-1X, cmrg-2X, cmrg-5X of tests.sh (user 2026-12-24). Leave-all-out = genotyping of people whose sequences are not in the panel, with the graphs, the SYNG
# indexes and the Locityper databases of the crossed tests. Everything of a test under SV (/moosefs). ONLY="PERSON ..." = a try, calls to SV/out.test.
#   graphs TOOL     Slurm, tux node of the crossed run: graph files of TOOL (cosigt impgd impgw syng, no calls) to SV/graphs, compared by checksum
#   locdb           lambda01: Locityper databases of the panel and links to the people's reads, for 104-locityper-slurm.sh
#   recruit N T     lambda01: impg recruit of every person as 94-sv-reads.sh, on the regions and sequences of the panel, N people at a time, T threads
#   task TOOL P     Slurm: sample phase of 54-holdout-run.sh on part P of NP of the regions (syng: chromosome P), files on /scratch, calls to SVO/all/run/TOOL
#   submit TOOL...  octopus01: one array per tool, 8 CPUs per task, NT tasks at a time, time limit TL (short limits start earlier)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); mode=$1; NP=60
if [ "$mode" = recruit ] || [ "$mode" = locdb ]; then source "$S0/config.sh"; fi
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
source "$S0/tests.sh"; XP=$X/$PANEL; M=$MP/genotype-human-holdout; M4=$MP/genotype-human-rerun464; U=$TP/new/soft; mkdir -p "$SV/logs"
# software of the holdout runs on this node: libraries, COSIGT sandboxes, impg 9d150ec, wrappers as in 95-sv-run.sh
soft() {
  mkdir -p "$U/wrap" "$U/sandbox"; exec 9> "$U/lock"; flock 9; [ ! -s "$U/done" ] || { exec 9>&-; return 0; }
  rsync -a "$M/lib" "$M/bin" "$M4/impg" "$M4/impg.commit" "$U/"; rsync -a "$M/in/cosigt_smk" "$U/"; [ "$(cat "$U/impg.commit")" = 9d150eceb12466aadcfa43a4e135ab757fd69c43 ]
  for f in "$M"/sandbox-tar/*.tar; do tar -C "$U/sandbox" -xf "$f"; done; for d in "$U"/sandbox/*/; do mkdir -p "$d/scratch"; done
  for w in bwa-mem2:bin/bwa-mem2.avx2 gfainject:bin/gfainject impg:impg/impg; do
    printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/%s "$@"\n' "$TP" "$U" "$U" "$U" "${w#*:}" > "$U/wrap/${w%%:*}"; chmod +x "$U/wrap/${w%%:*}"; done
  "$U/wrap/impg" --version >&2; echo 0 > "$U/done"; exec 9>&-; }
case $mode in
graphs)
  a=$2; src=$GL/$a/; mkdir -p "$GR/$a"; O=(-a --exclude '/*/HG*' --exclude '/*/NA*' --exclude '/*/done' --exclude '/*/sample.claim' --exclude '.tmp*')
  rsync "${O[@]}" "$src" "$GR/$a/"; d=$(rsync "${O[@]}" -c -n -i "$src" "$GR/$a/" | grep -c '^>f' || [ $? = 1 ]); [ "$d" -eq 0 ]
  k=$NR; [ "$a" != syng ] || k=$(cut -f1 "$BED" | sort -u | wc -l); n=$(ls -d "$GR/$a"/chr*/graph.done | wc -l); [ "$n" -eq "$k" ]; echo 0 > "$GR/$a.done"; log "$TEST $a: $n graph folders, $(du -sh "$GR/$a" | cut -f1), checksums equal";;
locdb)
  if [ -n "$FRAC" ]; then K=$MP/genotype-human-locityper/cmrg-hprc   # reads sampled from the BAMs of the 30X run
    for v in 1.8.2--hd612981_0 1.2.0--ha6fb395_0; do ln -sfn "$K/db.$v" "$SV/db.$v"; done; export K SV FRAC
    xargs -P 6 -I{} bash -c 'set -euo pipefail; o=$SV/reads/{}; [ ! -s "$o/realigned.bam.bai" ] || exit 0; mkdir -p "$o"; nice samtools view -@ 4 -b -s $FRAC -o "$o/realigned.bam" "$K/reads/{}/realigned.bam"; samtools index -@ 4 "$o/realigned.bam"' <<< "$SAMPLES"
    log "$TEST: $(ls "$SV"/reads/*/realigned.bam.bai | wc -l) BAMs at $FRAC"; exit 0; fi
  for v in 1.8.2--hd612981_0 1.2.0--ha6fb395_0; do d=$ROOT/ci-tmp/locityper/$PANEL/db.$v; rsync -a "$d/" "$SV/db.$v/"; n=$(rsync -a -c -n -i "$d/" "$SV/db.$v/" | grep -c '^>f' || [ $? = 1 ]); [ "$n" -eq 0 ]; [ "$(ls "$SV/db.$v"/loci/*/success | wc -l)" -eq "$NR" ]; done
  ln -sfn "$MP/genotype-human-locityper/$COHORT/reads" "$SV/reads"; log "$TEST: databases copied, $(ls "$SV"/reads/*/realigned.bam.bai | wc -l) BAMs there";;
recruit)
  export B=$W/holdout/impg-target/release/impg T=$3 NR SV REF BR=$SVH/reads FRAC TB=$W/lowcov; [ "$COHORT" != cmrg-hprc ] || BR=$READS
  [ "$PANEL" != cmrg-hprc ] || XP=$W/holdout; cp "$XP/recruit.bed" "$XP/recruit.seqs.tsv" "$SV/"; mkdir -p "$SV/recruit"; : > "$SV/logs/recruit.failed"
  one() { set -euo pipefail; s=$1; D=$SV/recruit/$s; [ ! -s "$D.done" ] || exit 0; mkdir -p "$D"; b=$BR/$s/realigned.bam
    if [ -n "$FRAC" ]; then mkdir -p "$TB"; b=$TB/$s.$FRAC.bam; samtools view -@ 8 -b -s "$FRAC" -o "$b" "$BR/$s/realigned.bam"; samtools index "$b"; fi
    taskset -c 64-127,192-255 nice -n 10 /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$D.time" "$B" recruit -a "$b" -r "$REF" -b "$SV/recruit.bed" -s "$SV/recruit.seqs.tsv" -O "$D" -t "$T" -v 1 > "$D.log" 2>&1
    [ "$(ls "$D"/*.mapped.fa.gz | wc -l)" -eq "$NR" ] && [ "$(ls "$D"/*.unmapped.fa.gz | wc -l)" -eq "$NR" ]; [ -z "$FRAC" ] || rm "$b" "$b.bai"; echo 0 > "$D.done"; }
  export -f one; log "recruit $TEST: $NS people, reads of $BR, impg $("$B" --version)"
  xargs -P "$2" -I{} bash -c 'one {} || echo {} >> "$SV/logs/recruit.failed"' <<< "$SAMPLES"
  n=$(wc -l < "$SV/logs/recruit.failed"); log "recruit $TEST: $n failed, $(ls "$SV"/recruit/*.done | wc -l) done"; [ "$n" -eq 0 ];;
task)
  a=$2; p=$3; dn=$SVO/done/$a.$p; [ ! -s "$dn" ] || { log "$a $p done before"; exit 0; }; mkdir -p "$SVO/done" "$SVO/all/run/$a" "$SVO/all/run/steps"; soft
  if [ "$a" = syng ]; then KEYS=$(cut -f1 "$BED" | sort -uV | sed -n "${p}p"); RG=$(awk -v c="$KEYS" '$1 == c {print $1 "_" $2 "_" $3}' "$BED")
  else KEYS=$(awk '{print $3 - $2, $1 "_" $2 "_" $3}' "$BED" | sort -k1,1nr | awk -v n=$NP -v p="$p" 'NR % n == p % n {print $2}'); RG=$KEYS; fi
  D=$LS/$a.$p${ONLY:+.test}; rm -rf "$D"; mkdir -p "$D/in/recruit" "$D/in/graph-ref" "$D/run/$a" "$D/run/steps"; [ -s "$GR/$a.done" ]
  log "start $TEST $a part $p on $(hostname -s): $(wc -w <<< "$KEYS") graphs, $(wc -w <<< "$RG") regions, $NS people"
  ln -s "$U/sandbox" "$U/wrap" "$U/impg.commit" "$D/"; ln -s "$U/cosigt_smk" "$LP" "$D/in/"; echo $SAMPLES > "$D/samples.txt"
  for s in $SAMPLES; do [ -s "$SV/recruit/$s.done" ]; mkdir -p "$D/in/recruit/$s"; for r in $RG; do cp "$SV/recruit/$s/$r.mapped.fa.gz" "$SV/recruit/$s/$r.unmapped.fa.gz" "$D/in/recruit/$s/"; done; done
  export HOLDOUT_L=$D REGIONS_BED=$BED PILOT_SAMPLES="" RUN=$D/run IMPGB=$U/wrap/impg IMPGC=$U/impg.commit COSGAF=1 SAMPLES_ONLY="$(echo $SAMPLES)"
  for k in $KEYS; do o=$D/run/$a/$k; rsync -a "$GR/$a/$k" "$D/run/$a/"
    case $a in   # the sample phase of the crossed run removed the bwa-mem2 index
    cosigt) mkdir -p "$o/idx"; singularity -s exec -B /scratch "$U/sandbox/4d9857c95df2fc38b7fb5cb19dfa44be" /opt/bwa-mem2-2.2.1_x64-linux/bwa-mem2.avx2 index -p "$o/idx/$k.fasta.gz" "$o/$k.fasta.gz";;
    impg*) "$U/wrap/bwa-mem2" index -p "$o/paths.fa" "$o/paths.fa";;
    syng) [ "$PANEL" != cmrg-hprc ] || XP=$X/sv-hprc   # same cohort, same GRCh38 files
      for x in "" .fai .gzi; do cp "$XP/cosigt-run/results/minimap2/$k/$k.fasta.gz$x" "$D/in/graph-ref/$k.grch38.fa.gz$x"; done;; esac
    bash "$S0/54-holdout-run.sh" job "$a" sample "$k"
    case $a in cosigt) n=$(ls "$o"/*/"$k/$k.cosigt_genotype.tsv" | wc -l);; impg*) n=$(ls "$o"/*.cos.tsv | wc -l);; syng) n=$(ls "$o"/*.default.calls.tsv | wc -l);; esac; [ "$n" -eq "$NS" ]
    rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf' --exclude '*.gfa' --exclude '*.og' --exclude pggb --exclude '*.fasta.gz*' --exclude view --exclude idx "$o" "$SVO/all/run/$a/"; rm -r "$o"; done
  rsync -a "$D/run/steps/" "$SVO/all/run/steps/"; rm -r "$D"; echo 0 > "$dn"; log "end $TEST $a part $p";;
submit)
  shift; for a in "$@"; do k=$NP; o=(); [ "$a" != syng ] || k=$(cut -f1 "$BED" | sort -u | wc -l)
    case $a in syng|cosigt) o=(-x tux05);; esac   # tux05: no HGSVC partitions, and singularity -H hides /scratch there (COSIGT steps)
    sbatch --parsable -p tux "${o[@]}" -c 8 --mem 40G -t "${TL:-8:00:00}" -J "$TEST.$a" -a "${A:-1-$k}%${NT:-12}" -o "$SV/logs/$a${ONLY:+.test}.%a.log" --wrap "TEST=$TEST ONLY='${ONLY:-}' bash $S0/105-new-people.sh task $a \$SLURM_ARRAY_TASK_ID"; done;;
*) log "unknown mode $mode"; exit 1;;
esac
