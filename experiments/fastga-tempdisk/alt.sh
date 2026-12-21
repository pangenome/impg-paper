# Settings of the alternatives (A per-pair, B species split, C Mash split) on top of config.sh (sourced on lambda01).
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
SWEEPGA=$W/sweepga-81ee448/bin/sweepga; MASHDIST=$W/mashdist-target/release/mashdist; BUILD_CPUS=96-127
# sweepga CLI flags that give impg 9d150ec's FastGA filter (its log: num-mappings 1:1 scaffold-filter many:many overlap 0.95
# scaffold-jump 50000 scaffold-mass 10000 scaffold-overlap 0.5 scaffold-dist 0 min-identity 0 scoring LogLengthIdentity)
SW_FILTER=(--num-mappings 1:1 --scaffold-filter many:many --overlap 0.95 --scaffold-jump 50k --scaffold-mass 10k --scaffold-overlap 0.5 --scaffold-dist 0 --min-aln-identity 0 --min-scaffold-identity 0)
HSEEDS=(--fastga-haplotype-seeds --fastga-frequency 2)
# mkfa OUT_PREFIX SRC_FA HAPLOTYPE...: FASTA (+ .fai, .haplotypes.txt) with the contigs of these haplotypes
mkfa() {
  local o=$1 src=$2; shift 2; printf '%s\n' "$@" > "$o.haplotypes.txt"
  awk -F'\t' 'NR == FNR {k[$1]; next} {split($1, a, "#"); if ((a[1] "#" a[2]) in k) print $1}' "$o.haplotypes.txt" "$src.fai" > "$o.contigs.txt"
  samtools faidx "$src" -r "$o.contigs.txt" > "$o.fa"; samtools faidx "$o.fa"
  [ "$(awk -F'#' '{print $1 "#" $2}' "$o.fa.fai" | sort -u | wc -l)" -eq $# ]
  log "mkfa $o: $# haplotypes, $(wc -l < "$o.fa.fai") contigs, $(awk '{s += $2} END {print s}' "$o.fa.fai") bp"
}
