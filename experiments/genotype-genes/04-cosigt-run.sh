#!/usr/bin/env bash
# Run COSIGT as genotype-cosigt/04-cosigt-run.sh runs it (master 4b345e6, kfilt patch, Snakemake 9.23.1, Apptainer, the
# shipped config.yaml.example with the same edits: paths, pansn_prefix S288C#0#, no plots, pggb threads 4, --keep-going),
# on one shard of a region BED, in its own clone (cosigt/<NAME>) and output directory (cosigt-runs/<NAME>). Shards run as
# separate Snakemake instances, because one instance schedules about one job per 1.6 s on a DAG of 18867 jobs (284 regions)
# whatever the cores. Containers are hard links of those pulled for genotype-check.
# TARGET: cosigt (genotyping, inputs cosigt-inputs) or graph (truth graphs, inputs cosigt-inputs-truth, as 11-cosigt-truth.sh).
# Writes cosigt-runs/<NAME>/done with the exit status of make run.
# Usage: 04-cosigt-run.sh NAME REGIONS.bed TARGET CORES   (CORES = taskset list; Snakemake gets as many cores as listed)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; BED=$2; TGT=$3; CPUS=$4
I=$W/cosigt-inputs; [ "$TGT" = graph ] && I=$W/cosigt-inputs-truth
C=$W/cosigt/$NAME; R=$W/cosigt-runs/$NAME
N=$(taskset -c "$CPUS" nproc)
SMK=$G/mamba/envs/cosigt/bin/snakemake; PY=$G/mamba/envs/cosigt/bin/python
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt
mkdir -p "$W/bin"; ln -sfn /usr/bin/apptainer "$W/bin/singularity"; export PATH=$W/bin:$PATH
if [ ! -d "$C" ]; then
  git clone -q "$G/cosigt" "$C"; git -C "$C" checkout -q --detach "$(git -C "$G/cosigt" rev-parse HEAD)"
  mkdir -p "$C/cosigt_smk/.snakemake"; cp -al "$G/cosigt/cosigt_smk/.snakemake/singularity" "$C/cosigt_smk/.snakemake/singularity"
fi
mkdir -p "$R/tmp"
log "start COSIGT $NAME: target $TGT, regions $BED ($(wc -l < "$BED")), inputs $I, cores $CPUS ($N), cosigt $(git -C "$C" rev-parse --short HEAD), snakemake $($SMK --version), $(apptainer --version)"
cd "$C"
git apply --reverse --check "$G/scripts/cosigt-kfilt-empty.patch" 2>/dev/null || git apply "$G/scripts/cosigt-kfilt-empty.patch"
git diff --stat >&2
[ -f .cosigt.mk ] || make init SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" > "$R/init.log" 2>&1
cp "$I/assemblies.tsv" cosigt_smk/config/assemblies.tsv
cp "$I/samples.tsv" cosigt_smk/config/samples.tsv
cp "$BED" cosigt_smk/config/regions.bed
sed -e "s|^output: .*|output: $R/results|" -e "s|^reference: .*|reference: $I/ref.fa|" -e "s|^pansn_prefix: .*|pansn_prefix: S288C#0#|" \
    -e "s|^tmpdir: .*|tmpdir: $R/tmp|" -e "s|^  tmpdir: /tmp|  tmpdir: $R/tmp|" -e "s|^odgi_viz: .*|odgi_viz: false|" -e "s|^pangene_viz: .*|pangene_viz: false|" -e "/^pggb:/,/^[a-z]/ s|^  threads: 24|  threads: 4|" \
    cosigt_smk/config/config.yaml.example > cosigt_smk/config/config.yaml
rc=0; diff cosigt_smk/config/config.yaml.example cosigt_smk/config/config.yaml >&2 || rc=$?
[ "$rc" -eq 1 ] || { log "diff of config.yaml exited $rc, expected 1"; exit 1; }
rm -rf cosigt_smk/benchmarks
if [ -n "$(ls cosigt_smk/.snakemake/locks 2>/dev/null)" ]; then log "stale locks, unlocking"; make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" SMK_ARGS=--unlock > "$R/unlock.log" 2>&1; fi
make check SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" > "$R/check.log" 2>&1
A=1; while [ -f "$R/time.$A.txt" ]; do A=$((A + 1)); done
rc=0; /usr/bin/time -v -o "$R/time.$A.txt" taskset -c "$CPUS" make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES="$N" TARGET="$TGT" SMK_ARGS=--keep-going > "$R/run.$A.log" 2>&1 || rc=$?
grep -E "Elapsed|Maximum resident" "$R/time.$A.txt" >&2
[ ! -d cosigt_smk/benchmarks ] || mv cosigt_smk/benchmarks "$R/benchmarks.$A"
log "COSIGT $NAME attempt $A: make run exited $rc, failed jobs $(grep -c 'Error in rule' "$R/run.$A.log"): $(grep -A4 'Error in rule' "$R/run.$A.log" | grep -oE 'Error in rule [a-z_0-9]+' | sort | uniq -c | paste -sd ';')"
echo "$rc" > "$R/done"
log "end COSIGT $NAME"
