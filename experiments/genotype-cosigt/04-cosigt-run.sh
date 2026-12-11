#!/usr/bin/env bash
# Run COSIGT (davidebolo1993/cosigt master 4b345e6; Snakemake 9.23.1 in a micromamba env as in the COSIGT docs, Apptainer
# 1.3.5, containers pinned by the pipeline) on the yeast12 inputs made by 03-cosigt-inputs.sh. Pipeline settings are the
# shipped config.yaml.example except paths, pansn_prefix S288C#0#, odgi_viz and pangene_viz off (no plots, no annotation)
# and pggb threads 4 instead of 24 (more regions at once on 32 cores; graph parameters unchanged).
# One local patch, cosigt-kfilt-empty.patch: kfilt exits 1 on an empty FASTA ("could not detect file format"), which is the
# unmapped-read file of a sample whose reads all map (pos.S288C.*); the patch then recruits no unmapped reads.
# Snakemake 8.30 (lambda01 guix) is not used: after each job it ran `conda info` inside the container and failed
# ("conda: not found", exit 127) although conda was not a deployment method.
# Snakemake runs with --keep-going: a region COSIGT cannot type (no assembly spans both 1 kb flanks, so bedtools_getfasta
# writes an empty FASTA and samtools faidx exits 1) is logged and left without a call instead of stopping every region.
# A re-run resumes from the finished outputs; each attempt keeps its own time.N.txt.
# Environment (optional): COSIGT_DIR (clone, default $W/cosigt), COSIGT_INPUTS (default $W/cosigt-inputs), COSIGT_TARGET
# (default cosigt; graph = per-region graphs only, used for the truth graphs of 11-cosigt-truth.sh).
# Usage: 04-cosigt-run.sh NAME REGIONS.bed   (lambda01, cores 0-31; NAME = run directory under cosigt-runs/)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BED=$2
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
I=${COSIGT_INPUTS:-$W/cosigt-inputs}
C=${COSIGT_DIR:-$W/cosigt}
TGT=${COSIGT_TARGET:-cosigt}
R=$W/cosigt-runs/$NAME
SMK=$W/mamba/envs/cosigt/bin/snakemake
PY=$W/mamba/envs/cosigt/bin/python
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt   # the guix python of snakemake has no CA bundle; container pulls fail without it
mkdir -p "$W/bin"; ln -sfn /usr/bin/apptainer "$W/bin/singularity"; export PATH=$W/bin:$PATH   # snakemake calls `singularity`; on lambda01 that is guix singularity 2.6.1, which fails (setgroups: Permission denied)
mkdir -p "$R/tmp"
log "start COSIGT run $NAME (target $TGT, clone $C, inputs $I): regions $BED ($(grep -vc '^#' "$BED")), cosigt $(git -C "$C" rev-parse --short HEAD), snakemake $($SMK --version), $(apptainer --version)"
cd "$C"
git apply --reverse --check "$W/scripts/cosigt-kfilt-empty.patch" 2>/dev/null || git apply "$W/scripts/cosigt-kfilt-empty.patch"
git diff --stat >&2
[ -f .cosigt.mk ] || make init SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32
cp "$I/assemblies.tsv" cosigt_smk/config/assemblies.tsv
cp "$I/samples.tsv" cosigt_smk/config/samples.tsv
cp "$BED" cosigt_smk/config/regions.bed
sed -e "s|^output: .*|output: $R/results|" -e "s|^reference: .*|reference: $I/ref.fa|" -e "s|^pansn_prefix: .*|pansn_prefix: S288C#0#|" \
    -e "s|^tmpdir: .*|tmpdir: $R/tmp|" -e "s|^  tmpdir: /tmp|  tmpdir: $R/tmp|" -e "s|^odgi_viz: .*|odgi_viz: false|" -e "s|^pangene_viz: .*|pangene_viz: false|" -e "/^pggb:/,/^[a-z]/ s|^  threads: 24|  threads: 4|" \
    cosigt_smk/config/config.yaml.example > cosigt_smk/config/config.yaml
rc=0; diff cosigt_smk/config/config.yaml.example cosigt_smk/config/config.yaml >&2 || rc=$?   # show the changed keys
[ "$rc" -eq 1 ] || { log "diff of config.yaml exited $rc, expected 1 (files differ)"; exit 1; }
N=1; while [ -f "$R/time.$N.txt" ]; do N=$((N + 1)); done   # attempt number
[ ! -d cosigt_smk/benchmarks ] || mv cosigt_smk/benchmarks "$R/benchmarks.before.$N"   # per-rule benchmarks of an earlier run that did not finish
if [ -n "$(ls cosigt_smk/.snakemake/locks 2>/dev/null)" ]; then log "stale Snakemake locks: $(ls cosigt_smk/.snakemake/locks | paste -sd,), unlocking"; make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32 TARGET=$TGT SMK_ARGS=--unlock > "$R/unlock.log" 2>&1; fi
make check SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32 TARGET=$TGT > "$R/check.log" 2>&1
rc=0; /usr/bin/time -v -o "$R/time.$N.txt" make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32 TARGET=$TGT SMK_ARGS=--keep-going > "$R/run.$N.log" 2>&1 || rc=$?
grep -E "Elapsed|Maximum resident" "$R/time.$N.txt" >&2
mv cosigt_smk/benchmarks "$R/benchmarks.$N"
log "attempt $N: make run exited $rc, failed jobs: $(grep -c 'Error in rule' "$R/run.$N.log"), rules and regions: $(grep -A4 'Error in rule' "$R/run.$N.log" | grep -oE 'Error in rule [a-z_0-9]+|getfasta/chr[^/]+/[^/]+' | sort | uniq -c | paste -sd ';')"
log "end COSIGT run $NAME"
