#!/usr/bin/env bash
# Truth graphs for COSIGT's leave_all_out benchmark (Bolognini et al. 2026, Methods "Leave-all-out: CMRGs"; COSIGT
# workflow/rules/benchmark.smk benchmark_graph): per-region graphs built by COSIGT itself (TARGET=graph, same settings as
# 04-cosigt-run.sh) from the panel assemblies plus the held-out BBF#1 and BBF#2, so that every true haplotype is a path.
# BBF contigs come from the eval FASTA (eval.fa = yeast12-cer.fa + BBF; panel names, lengths and sampled sequences match).
# A separate COSIGT worktree (same commit 4b345e6) so that it can run next to the genotyping run; containers are hard links
# of the ones already pulled.
# Usage: 11-cosigt-truth.sh NAME REGIONS.bed   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BED=$2
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
I=$W/cosigt-inputs-truth
Y=$ROOT/analysis/yeast12/genotype
EFA=$Y/eval.fa
C=$W/cosigt-truth
export PATH=$TOOLS:$PATH
log "start truth inputs: panel assemblies of $W/cosigt-inputs plus BBF#1, BBF#2 from $EFA"
mkdir -p "$I/assemblies"
cp "$W/cosigt-inputs/ref.fa" "$W/cosigt-inputs/ref.fa.fai" "$I/"   # a copy: COSIGT binds only the inputs directory into its containers
cp "$W/cosigt-inputs/samples.tsv" "$I/samples.tsv"
printf 'chromosome\tfasta\n' > "$I/assemblies.tsv"
tail -n +2 "$W/cosigt-inputs/assemblies.tsv" | while IFS=$'\t' read -r c fa; do
  grep -E "^BBF#[12]#$c\b" "$EFA.fai" | cut -f1 > "$I/assemblies/$c.bbf.ids"
  [ "$(wc -l < "$I/assemblies/$c.bbf.ids")" = 2 ] || { log "$c: expected 2 BBF contigs, found $(wc -l < "$I/assemblies/$c.bbf.ids")"; exit 1; }
  { samtools faidx "$EFA" -r "$W/cosigt-inputs/assemblies/$c.ids"; samtools faidx "$EFA" -r "$I/assemblies/$c.bbf.ids"; } | bgzip -c > "$I/assemblies/$c.fa.gz"
  samtools faidx "$I/assemblies/$c.fa.gz"
  printf '%s\t%s\n' "$c" "$I/assemblies/$c.fa.gz" >> "$I/assemblies.tsv"
  log "$c: $(wc -l < "$I/assemblies/$c.fa.gz.fai") contigs ($(paste -sd, "$I/assemblies/$c.bbf.ids") added)"
done
if [ ! -d "$C" ]; then
  git -C "$W/cosigt" worktree add --detach "$C" "$(git -C "$W/cosigt" rev-parse HEAD)"
  mkdir -p "$C/cosigt_smk/.snakemake"
  cp -al "$W/cosigt/cosigt_smk/.snakemake/singularity" "$C/cosigt_smk/.snakemake/singularity"
  [ ! -f "$W/cosigt/.cosigt.mk" ] || cp "$W/cosigt/.cosigt.mk" "$C/.cosigt.mk"
fi
COSIGT_DIR=$C COSIGT_INPUTS=$I COSIGT_TARGET=graph bash "$W/scripts/04-cosigt-run.sh" "$NAME" "$BED"
log "end truth graphs $NAME"
