#!/usr/bin/env bash
# Inversion truth set for the yeast12nd chrV haplotypes: one sequence per haplotype (CIH#1 and CIH#2 contigs ordered and oriented
# on S288C, invtruth.py scaffold), minimap2 -x asm20 --eqx and nucmer 4 (--maxmatch -c 100 -b 500 -l 50, delta-filter -m -i 70 -l 100;
# sensitive at the 80% identity between clades) for each of the 66 haplotype pairs, SyRI 1.7.1 -f (INV, INVTR, INVDP),
# calls mapped back to the input sequences (invtruth.py collect).
# Usage: 29-inv-truth.sh SCRIPTDIR THREADS   (on octopus01; SyRI env in /moosefs/guarracino/tools/micromamba/root/envs/syri)
# Output: $W/invtruth/truth.tsv, per pair $W/invtruth/syri/<A>__<B>syri.out
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
export PATH=/moosefs/guarracino/tools/micromamba/root/envs/syri/bin:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
W=/tmp/impg-paper/filter-paths; FA=$W/in/chrV.fa.gz; O=$W/invtruth
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O/hap" "$O/syri"; cd "$O"
log "start 29-inv-truth.sh: scripts $S ($(cat "$S/COMMIT")), minimap2 $(minimap2 --version), nucmer $(nucmer --version), syri $(syri --version), threads $T"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
cut -f1,2 "$FA.fai" | awk -F'\t' '{split($1, a, "#"); print a[1] "_" a[2] "\t" $1 "\t" $2}' > seqs.tsv
for h in $(cut -f1 seqs.tsv | sort -u); do
  awk -v h=$h '$1 == h {print $2}' seqs.tsv > hap/$h.list
  samtools faidx "$FA" -r hap/$h.list > hap/$h.contigs.fa
done
for h in $(cut -f1 seqs.tsv | sort -u); do
  if [ "$(wc -l < hap/$h.list)" = 1 ]; then
    { echo '>chrV'; grep -v '^>' hap/$h.contigs.fa; } > hap/$h.fa
    awk -v h=$h '$1 == h {print $2 "\t0\t" $3 "\t+\t0"}' seqs.tsv > hap/$h.map
  else
    minimap2 -x asm20 -t "$T" hap/S288C_0.contigs.fa hap/$h.contigs.fa > hap/$h.toS288C.paf 2> hap/$h.toS288C.log
    python3 -I "$S/indel-concordance/invtruth.py" scaffold hap/$h.toS288C.paf hap/$h.contigs.fa hap/$h.fa hap/$h.map
  fi
  samtools faidx hap/$h.fa
  log "$h: $(wc -l < hap/$h.list) sequences, $(cut -f2 hap/$h.fa.fai) bp"
done
haps=($(cut -f1 seqs.tsv | sort -u)); n=${#haps[@]}
pairs=(); for ((i = 0; i < n; i++)); do for ((j = i + 1; j < n; j++)); do pairs+=("${haps[i]}__${haps[j]}"); done; done
log "${#pairs[@]} haplotype pairs"
run() {  # one pair and aligner, reference = first haplotype; SyRI -f keeps every alignment (its default drops identity < 90%)
  al=${1%%:*}; p=${1#*:}; a=${p%%__*}; b=${p##*__}; d=syri/$al; [ -s $d/${p}syri.out ] && return 0
  if [ $al = mm2 ]; then
    minimap2 -ax asm20 --eqx -t 4 hap/$a.fa hap/$b.fa 2> $d/$p.aln.log | samtools view -b -o $d/$p.bam - 2>> $d/$p.aln.log
    in=(-c $d/$p.bam -F B)
  else
    nucmer --maxmatch -c 100 -b 500 -l 50 -t 4 -p $d/$p hap/$a.fa hap/$b.fa > $d/$p.aln.log 2>&1
    delta-filter -m -i 70 -l 100 $d/$p.delta > $d/$p.f.delta 2>> $d/$p.aln.log
    show-coords -THrd $d/$p.f.delta > $d/$p.coords 2>> $d/$p.aln.log
    in=(-c $d/$p.coords -d $d/$p.f.delta -F T)
  fi
  syri "${in[@]}" -r hap/$a.fa -q hap/$b.fa -f --nc 1 --dir $d --prefix "$p" > $d/$p.syri.log 2>&1 || { echo "syri failed on $al $p: $(tail -3 $d/$p.syri.log)" >&2; return 1; }
  rm -f $d/$p.bam $d/$p.delta $d/${p}syri.vcf
  echo "[$(date '+%F %T %Z')] $al $p: $(awk -F'\t' '$11 == "INV" || $11 == "INVTR" || $11 == "INVDP" {c[$11]++} $11 == "SYN" {s += $3 - $2 + 1} END {printf "SYN %d bp; ", s; for (k in c) printf "%s %d ", k, c[k]}' $d/${p}syri.out)" >&2
}
export -f run
mkdir -p syri/mm2 syri/nucmer
for al in mm2 nucmer; do printf "$al:%s\n" "${pairs[@]}"; done | xargs -P $((T / 4)) -I{} bash -euo pipefail -c 'run {}'
for al in mm2 nucmer; do for p in "${pairs[@]}"; do [ -s syri/$al/${p}syri.out ] || { log "missing syri/$al/${p}syri.out"; exit 1; }; done; done
{ python3 -I "$S/indel-concordance/invtruth.py" collect hap syri/mm2 mm2; python3 -I "$S/indel-concordance/invtruth.py" collect hap syri/nucmer nucmer | tail -n +2; } > truth.tsv 2> truth.log
cat truth.log >&2
# size distribution per type (bp on side a)
awk -F'\t' 'NR > 1 {split($1, a, ":"); print a[1] "_" $2 "\t" $9}' truth.tsv | sort -k1,1 -k2,2n | awk -F'\t' 'function out() {if (n) printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\n", k, n, l[1], l[int(n * .1) + 1], l[int((n + 1) / 2)], l[int(n * .9) + 1], l[n]}
  $1 != k {out(); k = $1; n = 0} {l[++n] = $2} END {out()}' | { printf 'aligner_type\tcalls\tmin\tp10\tmedian\tp90\tmax\n'; cat; } > truth.sizes.tsv
cat truth.sizes.tsv >&2
log "end 29-inv-truth.sh"
