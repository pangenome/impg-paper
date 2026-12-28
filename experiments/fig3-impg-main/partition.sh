#!/usr/bin/env bash
# Fig. 3b regions of yeast12nd redone with impg main (built by build.sh): impg index, then impg partition -o bed on the 3 wfmash
# PAF sets (all pairs, tree:5:2:0.05, giant:0.99), same command and parameters as yeast235/06-graph.sh part a (-w 100000 -d $D),
# same PAFs and FASTA (lambda01:yeast235, md5-checked), then partition_stats.py.
# Usage: [MERGE_D=25k] [W=DIR] partition.sh IMPGDIR SCRIPTS [THREADS]   (on octopus07; SCRIPTS = a copy of experiments/). Output: $W/part/out/SET/.
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
IMPGDIR=$1; S=$2; T=${3:-32}
S7=$(cut -d' ' -f2 "$IMPGDIR/BUILD.txt" | cut -c1-7)
W=${W:-/scratch/guarracino/tmp/impg-paper/fig3-$S7}; P=$W/part; D=${MERGE_D:-25k}
L=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$P/in" "$P/out"; cd "$P"
log "start partition.sh: host $(hostname), $(impg --version), $(cat "$IMPGDIR/BUILD.txt"), merge distance $D, threads $T, output $P"
rsync -aL "$L/input/yeast12nd.fa" "$L/input/yeast12nd.fa.fai" in/
for s in none giant_0.99 tree_5_2_0.05; do rsync -aL "$L/align/yeast12nd/wfmash/$s/paf/aln/alignments.paf" "in/wfmash.$s.paf"; done
printf '%s  %s\n' 88580be367fff32668352d6763a5da4b in/wfmash.none.paf d4dadfff719e631289e29bf64dd1527c in/wfmash.giant_0.99.paf \
  938d204d9903598e16a753817538d83e in/wfmash.tree_5_2_0.05.paf 8679d3b36cc0c4b78134b2fd58efbce9 in/yeast12nd.fa | md5sum -c
FA=$P/in/yeast12nd.fa
for s in none tree_5_2_0.05 giant_0.99; do
  l=wfmash.$s.paf; O=$P/out/$l; mkdir -p "$O"
  log "$l: $(wc -l < "in/$l") PAF records"
  t0=$(date +%s)
  impg index -a "in/$l" -i "$P/$l.impg" --sequence-files "$FA" -f -t "$T" > "$O/index.log" 2>&1
  impg partition -a "in/$l" -i "$P/$l.impg" --sequence-files "$FA" -w 100000 -d $D -o bed --output-folder "$O" -t "$T" > "$O/partition.bed.log" 2>&1
  python3 -I "$S/yeast235/partition_stats.py" "$O/partitions.bed" "$FA.fai" > "$O/partition.stats.tsv"
  log "$l: $(($(date +%s) - t0)) s, $(tail -1 "$O/partition.stats.tsv" | tr '\t' ' ')"
done
log "end partition.sh"
