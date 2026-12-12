# Settings of the hapseeds experiment: the yeast235 settings (ROOT, THREADS, TZ, log, C library paths), a newer impg,
# the 4 FastGA configurations and the CPUs the runs are pinned to. Sourced by every script here (on lambda01).
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=$ROOT/ci-tmp/hapseeds
IMPG_DIR=$W/impg; IMPG=$IMPG_DIR/target/release/impg
FA=$ROOT/input/yeast12.fa                     # the yeast12 input of the paper's FastGA PAF (12 haplotypes, 310 contigs)
SPECIES=$ROOT/input/yeast12.species.tsv
CHRV=$ROOT/ci-tmp/sharing/chrV.fa             # chrV of the 12 haplotypes, as in experiments/graph-sharing/01-build.sh
REFBED=$ROOT/analysis/yeast12/fig5/fastga.none.paf/ref.nuclear.bed   # the 16 nuclear S288C#0 chromosomes, as in figures/run.sh
CPUS=96-127   # 32 physical cores of NUMA node 1; their hyperthread siblings 224-255 stay free
PIN="numactl --physcpubind=$CPUS --membind=1"
# NAME|flags of impg align / impg graph
CONFIGS="default|
mm11|--num-mappings 1:1
hapseeds|--fastga-haplotype-seeds
hapseeds_mm11|--fastga-haplotype-seeds --num-mappings 1:1"
flags_of() { awk -F'|' -v n="$1" '$1 == n {print $2; f = 1} END {exit !f}' <<< "$CONFIGS"; }
# run TABLE NAME COMMAND...: COMMAND on the pinned CPUs under /usr/bin/time -v; appends to TABLE name, exit, wall s, user s,
# sys s, peak RSS KiB, 1-min load average and mean busy % of the pinned CPUs over 2 s just before the start, end time.
run() {
  local tab=$1 name=$2 rc=0 tf la busy; shift 2
  tf=$W/time/$name.time; mkdir -p "$W/time"
  la=$(cut -d' ' -f1 /proc/loadavg)
  busy=$(mpstat -P "$CPUS" 2 1 | awk '/^Average/ && $2 ~ /^[0-9]+$/ {s += 100 - $NF; n++} END {printf "%.1f", s / n}')
  log "start $name (load $la, pinned CPUs $CPUS busy $busy%): $*"
  $PIN /usr/bin/time -v -o "$tf" "$@" || rc=$?
  local wall user sys rss
  wall=$(awk -F': ' '/Elapsed \(wall clock\)/ {n = split($2, t, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s}' "$tf")
  user=$(awk -F': ' '/User time/ {print $2}' "$tf"); sys=$(awk -F': ' '/System time/ {print $2}' "$tf")
  rss=$(awk -F': ' '/Maximum resident/ {print $2}' "$tf")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$rc" "$wall" "$user" "$sys" "$rss" "$la" "$busy" "$(date -Is)" >> "$tab"
  log "end $name: exit $rc, wall ${wall}s user ${user}s sys ${sys}s peak RSS ${rss} KiB"
  return "$rc"
}
# Middle-way candidates (05-candidates.sh): NAME|flags of impg align
CANDS="f24_mm11|--fastga-frequency-multiplier 2 --num-mappings 1:1
f36_mm11|--fastga-frequency-multiplier 3 --num-mappings 1:1
f48_mm11|--fastga-frequency-multiplier 4 --num-mappings 1:1
f48|--fastga-frequency-multiplier 4
f100_mm11|--fastga-frequency 100 --num-mappings 1:1
f200_mm11|--fastga-frequency 200 --num-mappings 1:1
hapf1_mm11|--fastga-haplotype-seeds --fastga-frequency 1 --num-mappings 1:1
hapf2_mm11|--fastga-haplotype-seeds --fastga-frequency 2 --num-mappings 1:1
hapf3_mm11|--fastga-haplotype-seeds --fastga-frequency 3 --num-mappings 1:1
hapf5_mm11|--fastga-haplotype-seeds --fastga-frequency 5 --num-mappings 1:1
batch25M_mm11|--batch-bytes 25M --num-mappings 1:1
batch50M_mm11|--batch-bytes 50M --num-mappings 1:1"
cand_flags() { awk -F'|' -v n="$1" '$1 == n {print $2; f = 1} END {exit !f}' <<< "$CANDS"; }
