#!/usr/bin/env bash
# COSIGT's minimap2_align_batches jobs of the SV graph phase on several hosts, because one host needs hours for the 1,452 jobs:
# the same command and container as cosigt_smk/workflow/rules/minimap2.smk at 4b345e6. Hosts share the list through mkdir claims on /moosefs.
# Usage: 97-sv-align.sh JOBS [CPUS]   (runs until no PAF is missing or claimed) | 97-sv-align.sh test CHR SAMPLE (md5 against the PAF of the Snakemake run)
set -euo pipefail
SV=/moosefs/guarracino/impg-paper/genotype-human-sv; R=$SV/cosigt-run/results/minimap2; C=$SV/align-claims; mkdir -p "$C" "$SV/logs/align"
IMG=$SV/align-sandbox   # apptainer build --sandbox of the .simg of docker://davidebolo1993/minimap2:2.31 (singularity 2.6.1 of the tux nodes does not read the .simg)
SING=$(command -v apptainer || command -v singularity); export SV R C IMG SING
one() { set -euo pipefail; c=$1; s=$2; out=$3
  awk -F'\t' -v s="$s" '{split($1, p, "#")} p[1] == s {print $1}' "$SV/partitions/$c.fa.gz.fai" > "$out.ids"
  $SING exec -B /moosefs "$IMG" bash -c "set -euo pipefail; samtools faidx -r '$out.ids' '$SV/partitions/$c.fa.gz' | minimap2 -x asm20 --eqx -c -t 3 '$R/$c/$c.fasta.gz' - | bgzip -c > '$out'" 2> "$SV/logs/align/$c.$s.log"; }
job() { set -euo pipefail; c=$1; s=$2; f=$R/$c/batches/paf/$s.paf.gz; [ -s "$f" ] && return 0; mkdir "$C/$c.$s" 2> /dev/null || return 0
  hostname > "$C/$c.$s/host"; t=$(date +%s); mkdir -p "$R/$c/batches/paf" "$R/$c/batches/ids"
  # explicit || return: set -e is off inside a function called with ||
  one "$c" "$s" "$C/$c.$s/paf.gz" || return 1
  grep -q 'M::main. Real time' "$SV/logs/align/$c.$s.log" || return 1
  mv "$C/$c.$s/paf.gz.ids" "$R/$c/batches/ids/$s.txt" && mv "$C/$c.$s/paf.gz" "$f" || return 1
  echo "[$(date -Is)] $(hostname) $c $s $(($(date +%s) - t)) s"; }
export -f one job
if [ "$1" = test ]; then d=$(mktemp -d "$C/test.XXXX"); one "$2" "$3" "$d/paf.gz"; zcat "$d/paf.gz" | md5sum; zcat "$R/$2/batches/paf/$3.paf.gz" | md5sum; exit; fi
list() { for c in "$@"; do cut -d'#' -f1 "$SV/partitions/$c.fa.gz.fai" | sort -u | sed "s/^/$c /"; done; }
pool() { taskset -c "$CPUS" xargs -P "$1" -L1 bash -c 'job "$0" "$1" || { echo "failed $0 $1 on $(hostname)"; exit 255; }'; }
CPUS=${2:-0-$(($(nproc --all) - 1))}
list chr{2..22} | pool "$1"; list chr1 | pool $((($1 + 1) / 2))   # chr1 last and half as many at once: up to 28 GB per job, the others up to 16 GB
echo "end $(hostname) $(date -Is)"
