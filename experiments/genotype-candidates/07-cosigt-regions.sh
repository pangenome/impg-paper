#!/usr/bin/env bash
# COSIGT on a region BED, run as genotype-cosigt/04-cosigt-run.sh runs it (same COSIGT commit and kfilt patch, same inputs,
# config.yaml.example with the same edits, --keep-going), but in a separate clone and output directory under syncmer-k, so
# that it does not touch the all-regions run. Containers are hard links of the ones already pulled.
# Usage: 07-cosigt-regions.sh NAME REGIONS.bed   (lambda01, pinned by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BED=$2
W=$ROOT/ci-tmp/genotype-check
SK=$ROOT/ci-tmp/syncmer-k
I=$W/cosigt-inputs
C=$SK/cosigt
R=$SK/regions/cosigt-$NAME
SMK=$W/mamba/envs/cosigt/bin/snakemake
PY=$W/mamba/envs/cosigt/bin/python
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt
mkdir -p "$SK/bin"; ln -sfn /usr/bin/apptainer "$SK/bin/singularity"; export PATH=$SK/bin:$PATH
if [ ! -d "$C" ]; then
  git clone -q "$W/cosigt" "$C"; git -C "$C" checkout -q --detach "$(git -C "$W/cosigt" rev-parse HEAD)"
  mkdir -p "$C/cosigt_smk/.snakemake"; cp -al "$W/cosigt/cosigt_smk/.snakemake/singularity" "$C/cosigt_smk/.snakemake/singularity"
  [ ! -f "$W/cosigt/.cosigt.mk" ] || cp "$W/cosigt/.cosigt.mk" "$C/.cosigt.mk"
fi
mkdir -p "$R/tmp"
log "start COSIGT $NAME: regions $BED ($(wc -l < "$BED")), cosigt $(git -C "$C" rev-parse --short HEAD) (all-regions clone $(git -C "$W/cosigt" rev-parse --short HEAD)), snakemake $($SMK --version), $(apptainer --version)"
cd "$C"
git apply --reverse --check "$W/scripts/cosigt-kfilt-empty.patch" 2>/dev/null || git apply "$W/scripts/cosigt-kfilt-empty.patch"
[ -f .cosigt.mk ] || make init SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32
cp "$I/assemblies.tsv" cosigt_smk/config/assemblies.tsv
cp "$I/samples.tsv" cosigt_smk/config/samples.tsv
cp "$BED" cosigt_smk/config/regions.bed
sed -e "s|^output: .*|output: $R/results|" -e "s|^reference: .*|reference: $I/ref.fa|" -e "s|^pansn_prefix: .*|pansn_prefix: S288C#0#|" \
    -e "s|^tmpdir: .*|tmpdir: $R/tmp|" -e "s|^  tmpdir: /tmp|  tmpdir: $R/tmp|" -e "s|^odgi_viz: .*|odgi_viz: false|" -e "s|^pangene_viz: .*|pangene_viz: false|" -e "/^pggb:/,/^[a-z]/ s|^  threads: 24|  threads: 4|" \
    cosigt_smk/config/config.yaml.example > cosigt_smk/config/config.yaml
diff "$W/cosigt/cosigt_smk/config/config.yaml" cosigt_smk/config/config.yaml >&2 || log "config.yaml differs from the all-regions run only in the lines above (expected: output and tmpdir)"
rm -rf cosigt_smk/benchmarks
make check SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32 TARGET=cosigt > "$R/check.log" 2>&1
rc=0; /usr/bin/time -v -o "$R/time.txt" make run SNAKEMAKE="$SMK" PYTHON="$PY" PROFILE=local SOFTWARE=apptainer CORES=32 TARGET=cosigt SMK_ARGS=--keep-going > "$R/run.log" 2>&1 || rc=$?
grep -E "Elapsed|Maximum resident" "$R/time.txt" >&2
[ ! -d cosigt_smk/benchmarks ] || mv cosigt_smk/benchmarks "$R/benchmarks"
log "make run exited $rc, failed jobs: $(grep -c 'Error in rule' "$R/run.log")"
[ "$rc" = 0 ]
log "end COSIGT $NAME"
