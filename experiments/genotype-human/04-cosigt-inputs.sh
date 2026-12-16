#!/usr/bin/env bash
# COSIGT master 4b345e6 (Snakemake 9.23.1 env and containers of genotype-check), run only up to the inputs both genotypers
# share, with every intermediate kept (--notemp):
#   PHASE graph  (TARGET=graph, --until bedtools_getfasta): minimap2 -x asm20 of each chromosome partition to the GRCh38
#                chromosome, impg 0.3.3 projection of each region, flagger filter, 200 kb merge, 1 kb flank filter,
#                bedtools getfasta (the region's alleles)
#   PHASE reads  (TARGET=cosigt, --until samtools_fasta_mapped kfilt_filter_unmapped): the reads of each sample in each
#                region and its unmapped reads kept by kfilt with the region's unique 31-mers
#   PHASE genotype (TARGET=cosigt, FULL=1): the rest of COSIGT (PGGB, odgi, panplexity, bwa-mem2, gfainject, gafpack,
#                cosigt) on the pilot samples, for COSIGT's calls on our inputs and its step times; the published calls stay the
#                comparator of record.
# Settings: config.yaml.example except paths, pansn_prefix grch38#1# (the shipped default), flagger_blacklist = the published
# flagger.exclude.hprcy2.bed, odgi_viz and pangene_viz off, minimap2 avo threads 3 instead of 6 (a chr22 batch used 1.9
# cores of 6: 469 s CPU in 243 s; minimap2 output does not depend on -t), kfilt threads 2 instead of 8 (8-thread jobs used
# 1.2-2.8 cores; on chr7_100946817_101058923 of HG00438, -t 2 and -t 8 keep the same 95 reads, and the read order differs
# between two -t 8 runs, so the order is not fixed in COSIGT either).
# Usage: 04-cosigt-inputs.sh PHASE CPUS   (CPUS = taskset list)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
PHASE=$1; CPUS=$2; N=$(taskset -c "$CPUS" nproc)
C=$W/cosigt; R=$W/cosigt-run
mkdir -p "$W/bin" "$R/tmp"; ln -sfn /usr/bin/apptainer "$W/bin/singularity"; export PATH=$W/bin:$PATH
if [ ! -d "$C" ]; then
  git clone -q https://github.com/davidebolo1993/cosigt "$C"; git -C "$C" checkout -q --detach 4b345e6
  mkdir -p "$C/cosigt_smk/.snakemake"; cp -al "$CS" "$C/cosigt_smk/.snakemake/singularity"
fi
[ "$(git -C "$C" rev-parse --short HEAD)" = 4b345e6 ] && [ -z "$(git -C "$C" status --porcelain --untracked-files=no)" ] || { log "COSIGT clone not at a clean 4b345e6"; exit 1; }
cd "$C"
[ -f .cosigt.mk ] || make init SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" > "$R/init.log" 2>&1
cp "$PART/assemblies.tsv" cosigt_smk/config/assemblies.tsv
printf 'sample\talignment\n' > cosigt_smk/config/samples.tsv
for s in $PILOT; do printf '%s\t%s\n' "$s" "$W/reads/$s/realigned.bam" >> cosigt_smk/config/samples.tsv; done
# the whole-CRAM check sample joins once its BAM exists (03c-whole.sh)
[ ! -s "$W/reads/${WHOLE%whole}.whole/realigned.bam.bai" ] || printf '%s\t%s\n' "$WHOLE" "$W/reads/${WHOLE%whole}.whole/realigned.bam" >> cosigt_smk/config/samples.tsv
cp "$RES/cmrgs_refined.hprcy1.bed" cosigt_smk/config/regions.bed
sed -e "s|^output: .*|output: $R/results|" -e "s|^reference: .*|reference: $REF|" -e "s|^tmpdir: .*|tmpdir: $R/tmp|" -e "s|^  tmpdir: /tmp|  tmpdir: $R/tmp|" \
    -e "s|^flagger_blacklist:.*|flagger_blacklist: $RES/flagger.exclude.hprcy2.bed|" -e "s|^odgi_viz: .*|odgi_viz: false|" -e "s|^pangene_viz: .*|pangene_viz: false|" \
    -e "/^  avo:/,/^  reads:/ s|^    threads: 6|    threads: 3|" -e "/^kfilt:/,/^  runtime/ s|^  threads: 8|  threads: 2|" \
    cosigt_smk/config/config.yaml.example > cosigt_smk/config/config.yaml
rc=0; diff cosigt_smk/config/config.yaml.example cosigt_smk/config/config.yaml >&2 || rc=$?
[ "$rc" -eq 1 ] || { log "diff of config.yaml exited $rc, expected 1"; exit 1; }
case $PHASE in
  graph) TGT=graph; UNTIL="bedtools_getfasta";;
  reads) TGT=cosigt; UNTIL="samtools_fasta_mapped kfilt_filter_unmapped"
         for s in $PILOT; do [ -s "$W/reads/$s/realigned.bam.bai" ] || { log "$s: realigned BAM missing"; exit 1; }; done;;
  # genotype (FULL=1, user 2026-12-16): COSIGT's own genotyping on the pilot samples, for its calls on our inputs and the
  # time and memory of each of its steps (Snakemake benchmark files): pggb_construct, odgi, panplexity, filter_nodes,
  # bwa-mem2, gfainject, gafpack, make_clusters, cosigt. The output directories of these rules and the tmpdir are links to
  # /moosefs, because nvme3n1 is 94% full; the dry run showed that only these rules run (8,803 jobs).
  genotype) TGT=cosigt; UNTIL=""
            [ -n "${FULL:-}" ] || { log "PHASE genotype needs FULL=1 (output on /moosefs)"; exit 1; }
            mkdir -p "$F/cosigt-results/tmp"
            for d in pggb bwa bwa-mem2 cluster cosigt gafpack gfainject odgi panplexity; do
              mkdir -p "$F/cosigt-results/$d"; [ -L "$R/results/$d" ] || { [ ! -e "$R/results/$d" ] || { log "$R/results/$d exists and is not a link"; exit 1; }; ln -s "$F/cosigt-results/$d" "$R/results/$d"; }
            done
            [ -L "$R/tmp" ] || { rmdir "$R/tmp"; ln -s "$F/cosigt-results/tmp" "$R/tmp"; }
            # every apptainer call under GNU time (apptainer-time.sh); the genotype rules rerun from the start (-R), so that all
            # of them are measured this way (the Snakemake benchmark files have no CPU time or RSS for most short jobs)
            cp "$S/apptainer-time.sh" "$W/bin/apptainer"; export COSIGT_TIME_LOG=$R/time.genotype.calls.tsv
            FORCE="-R pggb_construct bwamem2_index"
            for s in $PILOT; do [ -s "$W/reads/$s/realigned.bam.bai" ] || { log "$s: realigned BAM missing"; exit 1; }; done;;
  *) log "unknown PHASE $PHASE"; exit 1;;
esac
log "start COSIGT inputs, phase $PHASE: target $TGT until $UNTIL, $(wc -l < cosigt_smk/config/regions.bed) regions, samples $PILOT, cores $CPUS ($N), cosigt $(git rev-parse --short HEAD), snakemake $($SMK --version), $(apptainer --version)"
if [ -n "$(ls cosigt_smk/.snakemake/locks 2>/dev/null)" ]; then log "stale locks, unlocking"; make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" SMK_ARGS=--unlock > "$R/unlock.log" 2>&1; fi
make check SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" > "$R/check.$PHASE.log" 2>&1
# genotype phase: the containers must see /moosefs, where the output links point (make check binds only the paths of config.yaml)
if [ "$PHASE" = genotype ]; then
  AF=cosigt_smk/.cosigt/apptainer.args; B=$F/cosigt-results
  grep -q -- ",$B " "$AF" || sed -i "s|^-B \\([^ ]*\\)|-B \\1,$B|" "$AF"
  grep -q -- ",$B " "$AF" || { log "could not add $B to $AF: $(cat "$AF")"; exit 1; }; log "apptainer args: $(cat "$AF")"
fi
A=1; while [ -f "$R/time.$PHASE.$A.txt" ]; do A=$((A + 1)); done
rc=0; /usr/bin/time -v -o "$R/time.$PHASE.$A.txt" taskset -c "$CPUS" make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" \
  SMK_ARGS="--keep-going --notemp ${UNTIL:+--until $UNTIL} ${FORCE:-}" > "$R/run.$PHASE.$A.log" 2>&1 || rc=$?
grep -E "Elapsed|Maximum resident" "$R/time.$PHASE.$A.txt" >&2
[ ! -d cosigt_smk/benchmarks ] || { mkdir -p "$R/benchmarks.$PHASE.$A"; mv cosigt_smk/benchmarks/* "$R/benchmarks.$PHASE.$A/"; rmdir cosigt_smk/benchmarks; }
log "COSIGT inputs $PHASE attempt $A: make run exited $rc, failed jobs $(grep -c 'Error in rule' "$R/run.$PHASE.$A.log"): $(grep -A4 'Error in rule' "$R/run.$PHASE.$A.log" | grep -oE 'Error in rule [a-z_0-9]+' | sort | uniq -c | paste -sd ';')"
echo "$rc" > "$R/done.$PHASE"
log "end COSIGT inputs $PHASE"
