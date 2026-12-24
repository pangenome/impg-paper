#!/usr/bin/env bash
# Locityper on the crossed tests cmrg-hgsvc and sv-hprc (user 2026-12-23), where no published calls exist. lambda01, work directory ci-tmp/locityper/TEST.
#   db TEST T       locityper target on COSIGT's region sequences, then locityper augment (recommended by its documentation, 1.2.0 has no augment)
#   reads N T       102 sample-tests, N at a time with T threads (NA24385 has its whole BAM)
#   genotype N T    preproc and genotype of the sample-tests whose reads are done, waits for the databases and for the file go
# Versions: 1.8.2, then 1.2.0, the version of the published calls (user 2026-12-23).
# Usage: LV=VERSION 102-locityper-cross.sh MODE ...
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); H=$S0; mode=$1
XS=/moosefs/guarracino/impg-paper/genotype-human-cross/scripts
env_of() { (S0=$XS; TEST=$1; source "$XS/tests.sh" > /dev/null; echo "BED=$BED RESULTS=$SV/cosigt-run/results OUT=$H/$1"); }
list() { for t in cmrg-hgsvc sv-hprc; do (S0=$XS; TEST=$t; source "$XS/tests.sh"; for s in $SAMPLES; do echo "$t $s"; done); done; }
export CONF=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/scripts/config.sh LV H; source "$CONF"
case $mode in
db)
  export $(env_of "$2"); bash "$H/100-locityper.sh" db "$3"; cd "$OUT"
  [[ $LV = 1.2.0* ]] || timed steps.tsv "augment.$LV" apptainer exec -B "$ROOT" "$H/containers/locityper-$LV.sif" locityper augment -d "db.$LV" -@ "$3" > "augment.$LV.log" 2>&1
  echo 0 > "db.$LV.done";;
one_reads)
  t=$2; s=$3; T=$4; export $(env_of "$t"); mkdir -p "$OUT/reads" "$H/logs"; R=/moosefs/guarracino/impg-paper
  [ -s "$OUT/reads/$s.done" ] && exit 0
  ln -sfn "$W/reads/bwa_index.done" "$OUT/reads/bwa_index.done"
  if [ "$s" = NA24385 ]; then ln -sfn "$R/genotype-human-sv/reads/NA24385" "$OUT/reads/NA24385"
  else c=$R/genotype-human-sv/cram; [ -s "$c/$s.final.cram.ok" ] || c=$R/genotype-human-cross/cram
    READS_CRAM=$c bash "$H/100-locityper.sh" reads "$s" "$T" > "$H/logs/$t.$s.reads.log" 2>&1; rm "$OUT/reads/$s"/*.fq.gz; fi
  samtools quickcheck "$OUT/reads/$s/realigned.bam"; echo 0 > "$OUT/reads/$s.done";;
one_genotype)
  failed() { sed 's/\x1b\[[0-9;]*m//g' "$1" | grep -c "ERROR\] Error in locus" || [ $? = 1 ]; }   # regions that Locityper reports as failed, scored as no call
  t=$2; s=$3; T=$4; export $(env_of "$t"); n=$(wc -l < "$BED")
  # several augment instances can share a database (one lock per region): wait until every region is done
  augmented() { [[ $LV = 1.2.0* ]] || { [ "$(ls "$OUT/db.$LV"/loci/*/haplotypes-basis.fa.gz 2>/dev/null | wc -l)" -eq "$n" ] && ! ls "$OUT/db.$LV"/loci/*/augment.lock > /dev/null 2>&1; }; }
  while [ ! -s "$H/go" ] || [ ! -s "$OUT/db.$LV.done" ] || [ ! -s "$OUT/reads/$s.done" ] || ! augmented; do sleep 30; done
  [ ! -s "$OUT/gt.$LV/$s.done" ] || exit 0
  bash "$H/100-locityper.sh" genotype "$s" "$T" > "$H/logs/$t.$s.genotype.$LV.log" 2>&1
  [ $(($(ls "$OUT/gt.$LV/$s"/loci/*/res.json.gz | wc -l) + $(failed "$OUT/gt.$LV/$s.log"))) -eq "$n" ]; echo 0 > "$OUT/gt.$LV/$s.done";;
reads|genotype)
  mkdir -p "$H/logs"; F=$H/logs/$mode.$LV.failed; : > "$F"; [ "$(list | wc -l)" -eq 102 ]
  list | F=$F xargs -P "$2" -L 1 bash -c 'bash "$H/102-locityper-cross.sh" one_'"$mode"' "$1" "$2" '"$3"' > "$H/logs/$1.$2.'"$mode.$LV"'.run.log" 2>&1 || echo "$1 $2" >> "$F"' _
  log "$mode: $(wc -l < "$F") failed"; echo "$(wc -l < "$F")" > "$H/$mode.$LV.done";;
esac
