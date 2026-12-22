#!/usr/bin/env bash
# COSIGT SV benchmark, leave-zero-out (user 2026-12-21, faithful to Bolognini et al. 2026): 265 regions of resources/svs/svs_refined.hgsvcv3.bed,
# graphs from the 195 HGSVCv3 assembly files of 65 samples (hap1, hap2, unassigned) + CHM13 + GRCh38, reads of the 64 samples of
# resources/svs/1000G.hgsvcv3.txt (cosigt_paper 3d84bf8). Inputs on lambda01, data under SV (/moosefs), cores outside erikg's 0-63,128-191.
#   asm NJ          195 assemblies from EBI (not on the AWS mirror), NJ curl streams, md5 against the HGSVC3 batch manifests (resources/svs/hgsvcv3.md5.tsv)
#   partition T     per-chromosome bgzipped FASTA with the published contig lists (hgsvcv3.bychrom, PanSN SAMPLE#1|2|U#contig, CHM13 included),
#                   as 02-partition.sh; the file name gives the haplotype (asm-hap1 = 1, asm-hap2 = 2, asm-unassigned = U)
#   cosigt CPUS     COSIGT 4b345e6 shared steps as 04-cosigt-inputs.sh graph phase (minimap2 asm20, impg 0.3.3 projection, flagger, merge,
#                   getfasta) plus make_alignment_bed, config.yaml.example settings with the SV regions and flagger.exclude.hgsvcv3.bed
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"; source "$S0/tests.sh"   # TEST: cosigt and recruit also serve the crossed tests
RS=$S0/resources/svs; EBI=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working
SA=$SV/asm; SP=$SV/partitions; mkdir -p "$SV/logs"
hap_of() { case $1 in *asm-hap1*) echo 1;; *asm-hap2*) echo 2;; *asm-unassigned*) echo U;; *) log "no haplotype in $1"; return 1;; esac; }
case $1 in
asm)
  NJ=$2; mkdir -p "$SA"; df -h "$SV" | tail -1 >&2
  # EBI sent files of the right size with wrong bytes (60 of 195 on 2026-12-21, gzip CRC errors): a full-size .part with a wrong md5 is
  # a corrupt download: we keep it as .prev, fetch the file again and, if the new copy is corrupt too, repair it with 96-ebi-patch.py, up to 5 attempts
  get1() { local p=$1 size=$2 md5=$3 f a got; f=$SA/$(basename "$p"); [ -s "$f.ok" ] && return 0
    for a in 1 2 3 4 5; do
      [ -e "$f.part" ] && [ "$(stat -c %s "$f.part")" -ge "$size" ] || timed "$SV/logs/download.tsv" "$(basename "$p").$a" curl -sS --retry 20 --retry-all-errors -C - -o "$f.part" "$EBI/$p"
      got=$(md5sum < "$f.part" | cut -d' ' -f1)
      [ "$got" = "$md5" ] && { mv "$f.part" "$f"; echo "$md5" > "$f.ok"; log "$p: $(stat -c %s "$f") bytes, md5 ok (attempt $a)"; return 0; }
      log "$p: attempt $a: $(stat -c %s "$f.part") bytes, md5 $got, manifest $md5"
      if [ -e "$f.prev" ]; then
        timed "$SV/logs/download.tsv" "$(basename "$p").patch$a" python3 -I "$SV/scripts/96-ebi-patch.py" "$f.part" "$f.prev" "$EBI/$p"
        got=$(md5sum < "$f.part" | cut -d' ' -f1)
        [ "$got" = "$md5" ] && { mv "$f.part" "$f"; rm "$f.prev"; echo "$md5" > "$f.ok"; log "$p: $(stat -c %s "$f") bytes, md5 ok after 96-ebi-patch (attempt $a)"; return 0; }
        log "$p: patched md5 $got, manifest $md5"; rm "$f.prev"
      fi
      mv "$f.part" "$f.prev"
    done; return 1; }
  export -f get1 log timed; export SA SV EBI
  xargs -P "$NJ" -L1 bash -c 'set -euo pipefail; get1 "$0" "$1" "$2"' < "$RS/hgsvcv3.md5.tsv"
  n=$(ls "$SA"/*.ok | wc -l); log "asm: $n of $(wc -l < "$RS/hgsvcv3.md5.tsv") files with md5 ok, $(du -sh "$SA" | cut -f1)"; [ "$n" -eq 195 ];;
partition)
  T=$2; mkdir -p "$SP/tmp"; cd "$SP"; L=$RS/hgsvcv3.bychrom; CHRS=$(ls "$L" | sed 's/.ids.txt//' | sort -V)
  # COSIGT's chr1 list also holds the contigs of chr10-19 and its chr2 list those of chr20-22 (a prefix match): we keep such a contig
  # only on its own chromosome (user 2026-12-22). Any other contig listed twice stops the run.
  for c in $CHRS; do awk -v c="$c" '{print $1 "\t" c}' "$L/$c.ids.txt"; done | awk -F'\t' '{l[$1] = l[$1] "," $2} END {for (i in l) {
    if (l[i] ~ /^,chr1,chr1[0-9]$/ || l[i] ~ /^,chr2,chr2[0-2]$/) {sub(/^,chr[12],/, "", l[i]); n++} else sub(/^,/, "", l[i])
    if (l[i] ~ /,/) {print i " listed in " l[i] > "/dev/stderr"; bad = 1}; print i "\t" l[i]}
    print n + 0 " contigs removed from the chr1 and chr2 lists" > "/dev/stderr"; exit bad}' | sort > contig2chr.tsv
  log "published lists: $(wc -l < contig2chr.tsv) contigs, $(echo $CHRS | wc -w) chromosomes, $(grep -c '^chm13v2#' contig2chr.tsv) CHM13 contigs"
  split_one() { local f=$1 b p; b=$(basename "$f" .fasta.gz); [ -s "tmp/$b.done" ] && return 0
    p="${b%%.*}#$(hap_of "$b")#"
    zcat "$f" | awk -v b="$b" -v p="$p" 'BEGIN {while ((getline l < "contig2chr.tsv") > 0) {split(l, a, "\t"); c[a[1]] = c[a[1]] " " a[2]}}
      /^>/ {n = p substr($1, 2); k = (n in c) ? split(c[n], o, " ") : 0; for (i = 1; i <= k; i++) print ">" n > ("tmp/" o[i] "/" b ".fa"); if (k) {kept++; print n > ("tmp/" b ".names")} else dropped++; next}
      {for (i = 1; i <= k; i++) print > ("tmp/" o[i] "/" b ".fa")}
      END {print kept + 0, dropped + 0 > "tmp/" b ".counts"}'
    echo done > "tmp/$b.done"; }
  export -f split_one hap_of log
  for c in $CHRS; do mkdir -p "tmp/$c"; done
  ls "$SA"/*.fasta.gz | xargs -P "$T" -I{} bash -c 'set -euo pipefail; split_one {}'
  zcat "$CHM13" | awk 'BEGIN {while ((getline l < "contig2chr.tsv") > 0) {split(l, a, "\t"); c[a[1]] = c[a[1]] " " a[2]}}
    /^>/ {n = "chm13v2#1#" substr($1, 2); k = (n in c) ? split(c[n], o, " ") : 0; for (i = 1; i <= k; i++) print ">" n > ("tmp/" o[i] "/chm13.fa"); if (k) print n > "tmp/chm13.names"; next}
    {for (i = 1; i <= k; i++) print > ("tmp/" o[i] "/chm13.fa")}'
  for b in "$SA"/*.fasta.gz; do b=$(basename "$b" .fasta.gz); log "$b: kept dropped contigs $(cat "tmp/$b.counts")"; done
  cat tmp/*.names | sort > found.txt
  miss=$(cut -f1 contig2chr.tsv | sort -u | comm -23 - found.txt | wc -l)
  [ "$miss" -eq 0 ] || { log "$miss listed contigs not found: $(cut -f1 contig2chr.tsv | sort -u | comm -23 - found.txt | head -5 | paste -sd,)"; exit 1; }
  printf 'chromosome\tfasta\n' > assemblies.tsv
  for c in $CHRS; do
    [ -s "$c.fa.gz.fai" ] || { cat tmp/"$c"/*.fa | bgzip -@ "$T" > "$c.fa.gz.part"; mv "$c.fa.gz.part" "$c.fa.gz"; samtools faidx "$c.fa.gz"; }
    n=$(wc -l < "$c.fa.gz.fai"); e=$(awk -F'\t' -v c="$c" '$2 == c' contig2chr.tsv | wc -l); [ "$n" -eq "$e" ] || { log "$c: $n contigs written, $e listed"; exit 1; }
    printf '%s\t%s\n' "$c" "$SP/$c.fa.gz" >> assemblies.tsv
    log "$c: $n contigs from $(cut -d'#' -f1,2 "$c.fa.gz.fai" | sort -u | wc -l) haplotypes, $(awk '{s+=$2} END {print s}' "$c.fa.gz.fai") bp"
  done
  rm -rf tmp; log "end partition: $(wc -l < assemblies.tsv) lines in assemblies.tsv";;
cosigt)
  CPUS=$2; N=$(taskset -c "$CPUS" nproc); C=$SV/cosigt; R=$SV/cosigt-run
  if [ "$TEST" != sv-hgsvc ]; then   # crossed test: the cohort's alignments to GRCh38 exist, only the regions change
    case $TEST in *-hprc) SP=$PART; P=$W/cosigt-run;; *) SP=$SVH/partitions; P=$SVH/cosigt-run; [ "$(cat "$P/done.graph")" = 0 ];; esac
    mkdir -p "$R/results"; rsync -a "$P/results/minimap2" "$R/results/"; fi
  mkdir -p "$SV/bin" "$SV/logs" "$R/tmp"; ln -sfn /usr/bin/apptainer "$SV/bin/singularity"; export PATH=$SV/bin:$PATH
  if [ ! -d "$C" ]; then git clone -q https://github.com/davidebolo1993/cosigt "$C"; git -C "$C" checkout -q --detach 4b345e6
    mkdir -p "$C/cosigt_smk/.snakemake"; cp -a "$CS" "$C/cosigt_smk/.snakemake/singularity"; fi
  [ "$(git -C "$C" rev-parse --short HEAD)" = 4b345e6 ] && [ -z "$(git -C "$C" status --porcelain --untracked-files=no)" ] || { log "COSIGT clone not at a clean 4b345e6"; exit 1; }
  cd "$C"; [ -f .cosigt.mk ] || make init SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" > "$R/init.log" 2>&1
  cp "$SP/assemblies.tsv" cosigt_smk/config/assemblies.tsv; cp "$BED" cosigt_smk/config/regions.bed
  printf 'sample\talignment\n' > cosigt_smk/config/samples.tsv   # graph phase: no reads (recruitment by impg recruit, as the CMRG holdout)
  sed -e "s|^output: .*|output: $R/results|" -e "s|^reference: .*|reference: $REF|" -e "s|^tmpdir: .*|tmpdir: $R/tmp|" -e "s|^  tmpdir: /tmp|  tmpdir: $R/tmp|" \
      -e "s|^flagger_blacklist:.*|flagger_blacklist: $FLAG|" -e "s|^odgi_viz: .*|odgi_viz: false|" -e "s|^pangene_viz: .*|pangene_viz: false|" \
      -e "/^  avo:/,/^  reads:/ s|^    threads: 6|    threads: 3|" -e "/^kfilt:/,/^  runtime/ s|^  threads: 8|  threads: 2|" \
      cosigt_smk/config/config.yaml.example > cosigt_smk/config/config.yaml
  rc=0; diff cosigt_smk/config/config.yaml.example cosigt_smk/config/config.yaml >&2 || rc=$?; [ "$rc" -eq 1 ] || { log "diff of config.yaml exited $rc"; exit 1; }
  log "start COSIGT graph phase of $TEST: $(wc -l < cosigt_smk/config/regions.bed) regions, cores $CPUS ($N), cosigt $(git rev-parse --short HEAD)"
  make check SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET=graph > "$R/check.log" 2>&1
  A=1; while [ -f "$R/time.graph.$A.txt" ]; do A=$((A + 1)); done
  rc=0; /usr/bin/time -v -o "$R/time.graph.$A.txt" taskset -c "$CPUS" make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET=graph \
    SMK_ARGS="--keep-going --notemp --until bedtools_getfasta make_alignment_bed" > "$R/run.graph.$A.log" 2>&1 || rc=$?
  log "COSIGT $TEST graph attempt $A: exit $rc, failed jobs $(grep -c 'Error in rule' "$R/run.graph.$A.log" || [ $? = 1 ]), $(ls "$R"/results/bedtools/getfasta/*/*/*.fasta.gz 2>/dev/null | wc -l) region FASTAs"
  [ "$rc" -ne 0 ] || bash "$0" albed "$R/results/bedtools" "$R/results/bedtools" "$R/results/metadata/regions"
  echo "$rc" > "$R/done.graph"; [ "$rc" -eq 0 ];;
albed)
  # albed IN OUT REGIONS: rule make_alignment_bed of COSIGT 4b345e6 (the regions of impg recruit), same commands and container, because the graph
  # target of COSIGT leaves it out. IN/reference_bed -> OUT/alignment_bed
  apptainer exec -B /moosefs,"$ROOT" "$CS/8613091c5a56028d920661e4cca4248b.simg" bash -c 'set -euo pipefail
    for f in "$0"/reference_bed/*/*/*.bed.gz; do r=$(basename "$f" .bed.gz); c=${r%%_*}; o=$1/alignment_bed/$c/$r/$r.bed.gz; q=$2/$c/$r.bed; mkdir -p "${o%/*}"
      bedtools intersect -a "$f" -b <(bedtools sort -i "$q") -nonamecheck -u | gzip > "$o.part"
      bedtools intersect -a <(bedtools sort -i "$q") -b "$f" -nonamecheck -v | gzip >> "$o.part"; mv "$o.part" "$o"; done' "$2" "$3" "$4"
  n=$(ls "$3"/alignment_bed/*/*/*.bed.gz | wc -l); log "albed: $n regions"; [ "$n" -eq "$(ls "$2"/reference_bed/*/*/*.bed.gz | wc -l)" ];;
reads)
  # 94-sv-reads.sh for the 64 samples (NA24385 first, its whole realignment is the longest), 6 at a time, 16 threads, cores 64-127,192-255,
  # after the CMRG reads of 91-full38.sh (34 recruit outputs in the holdout directory) so that the two do not share cores
  H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/holdout
  while [ "$(ls "$H"/recruit/*.done | wc -l)" -lt 34 ] && [ ! -s "$H/logs/reads38.failed" ]; do sleep 120; done
  [ ! -s "$H/logs/reads38.failed" ]; : > "$SV/logs/reads.failed"
  (echo NA24385; sed 's|.*/||; s|\.final\.cram$||' "$RS/1000G.hgsvcv3.txt" | grep -v NA24385) > "$SV/samples64.order"
  xargs -P 6 -I{} bash -c "bash '$S0/94-sv-reads.sh' {} 16 64-127,192-255 > '$SV/logs/reads.{}.log' 2>&1 || echo {} >> '$SV/logs/reads.failed'" < "$SV/samples64.order"
  n=$(wc -l < "$SV/logs/reads.failed"); log "reads: $n failed samples"; [ "$n" -eq 0 ]; echo done > "$SV/logs/reads.all.done";;
recruit)
  # 94-sv-reads.sh again for the 64 samples once COSIGT's SV graph phase is done: reads are already there, so it runs only impg recruit
  # and once no 94-sv-reads.sh runs (the reads mode and the NA24385 run), so that no sample runs twice at once
  while [ ! -s "$SV/cosigt-run/done.graph" ] || [ "$(ls "$SV"/reads/*/realigned.bam.bai | wc -l)" -lt "$NS" ] || pgrep -u "$USER" -f '[9]4-sv-reads.sh' > /dev/null; do sleep 300; done
  [ "$(cat "$SV/cosigt-run/done.graph")" = 0 ]; : > "$SV/logs/recruit.failed"; log "recruit $TEST: start, $NS samples"
  xargs -P 6 -I{} bash -c "bash '$S0/94-sv-reads.sh' {} 16 64-127,192-255 > '$SV/logs/recruit.{}.log' 2>&1 || echo {} >> '$SV/logs/recruit.failed'" <<< "$SAMPLES"
  n=$(wc -l < "$SV/logs/recruit.failed"); log "recruit: $n failed samples"; [ "$n" -eq 0 ]; echo done > "$SV/logs/recruit.all.done";;
*) log "unknown mode $1"; exit 1;;
esac
