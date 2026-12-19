#!/usr/bin/env bash
# Wall time and peak memory (max RSS of the impg process, getrusage) of the impg commands of run.sh and partition.sh, for one
# impg build, on the inputs that run.sh and partition.sh of fig3-NEW already checked by md5; run.sh and partition.sh did not record memory.
# Usage: mem.sh IMPGDIR INPUTDIR [THREADS]   (on octopus07, after run.sh; INPUTDIR = /scratch/.../fig3-SHA7 of run.sh).
# Output: INPUTDIR/mem/SHA7/mem.tsv (step, seconds, max_rss_kb, exit code); graphs are written and removed per step.
set -euxo pipefail
export TZ=CET-1
IMPGDIR=$1; I=$2; T=${3:-32}
S7=$(cut -d' ' -f2 "$IMPGDIR/BUILD.txt" | cut -c1-7)
M=$I/mem/$S7; rm -rf "$M"; mkdir -p "$M/tmp"; cd "$M"
export PATH=$IMPGDIR:$PATH TMPDIR=$M/tmp
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
printf 'step\tseconds\tmax_rss_kb\texit\n' > mem.tsv
m() { local n=$1; shift; python3 -I -c 'import resource, subprocess, sys, time
t = time.time(); r = subprocess.call(sys.argv[2:], stdout=open(sys.argv[1] + ".log", "w"), stderr=subprocess.STDOUT)
print(f"{sys.argv[1]}\t{time.time() - t:.1f}\t{resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}\t{r}")' "$n" "$@" >> mem.tsv
  log "$(tail -1 mem.tsv)"; [ "$(tail -1 mem.tsv | cut -f4)" = 0 ] || { log "$n failed, see $M/$n.log"; exit 1; }; }
log "start mem.sh: host $(hostname), $(cat "$IMPGDIR/BUILD.txt"), inputs $I, threads $T"
FA=$I/in/yeast12nd.fa
m chrV.graph impg graph --sequence-files "$I/in/chrV.fa.gz" -g "$M/chrV.gfa" --temp-dir "$M/tmp" --deterministic -t "$T"
refp=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' "$M/chrV.gfa")
m chrV.gfa2vcf impg gfa2vcf -g "$M/chrV.gfa" -r "$refp" -o "$M/chrV.vcf" -t "$T"
m index.giant impg index -a "$I/in/wfmash.giant_0.99.paf" -i "$M/giant.impg" --sequence-files "$FA" -f -t "$T"
mkdir -p "$M/gfa"
m partition.gfa impg partition -a "$I/in/wfmash.giant_0.99.paf" -i "$M/giant.impg" --sequence-files "$FA" -w 100000 -d 20k -o gfa --separate-files --output-folder "$M/gfa" --deterministic -t "$T"
find "$M/gfa" -name '*.gfa' | sort -V > "$M/gfa.list"
m lace impg lace -l "$M/gfa.list" -o "$M/laced.gfa" --compress none --sequence-files "$FA" --fill-gaps 2 --deterministic -t "$T"
rm -r "$M/gfa" "$M/laced.gfa"
m index.fastga impg index -a "$I/in/fastga.none.paf" -i "$M/fastga.impg" --sequence-files "$FA" -f -t "$T"
while IFS=$'\t' read -r ctg a b name gs ge <&5; do
  m region.$name.gfa impg query -a "$I/in/fastga.none.paf" -i "$M/fastga.impg" --sequence-files "$FA" -r "$ctg:$a-$b" -d 10k -o gfa --deterministic --force-large-region -O "$M/$name" -t "$T"
done 5< "$I/in/candidates.bed"
for s in none tree_5_2_0.05 giant_0.99; do
  m part.$s.index impg index -a "$I/part/in/wfmash.$s.paf" -i "$M/$s.impg" --sequence-files "$I/part/in/yeast12nd.fa" -f -t "$T"
  m part.$s.bed impg partition -a "$I/part/in/wfmash.$s.paf" -i "$M/$s.impg" --sequence-files "$I/part/in/yeast12nd.fa" -w 100000 -d 20k -o bed --output-folder "$M/part.$s" -t "$T"
done
cat mem.tsv >&2
log "end mem.sh"
