#!/usr/bin/env bash
# Usage: prof.sh NAME OUTDIR COMMAND [ARGS...]
# Runs COMMAND under GNU time and samples the whole process tree every 5 s
# (RSS in KiB, %CPU, threads). Writes OUTDIR/prof/NAME.{time,samples.tsv,log,summary.tsv}.
set -euxo pipefail
name=$1; out=$2; shift 2
mkdir -p "$out/prof"
p=$out/prof/$name
echo -e "epoch\trss_kib\tpcpu\tthreads\tnprocs" > "$p.samples.tsv"
echo "[$(date -Is)] start $name: $*" | tee "$p.log"
${GNU_TIME:-/usr/bin/time} -v -o "$p.time" "$@" >> "$p.log" 2>&1 &
pid=$!
set +x   # the sampler loop would flood the trace
while kill -0 "$pid" 2>/dev/null; do
  ps -e -o pid=,ppid=,rss=,pcpu=,nlwp= | awk -v root="$pid" -v t="$(date +%s)" '
    {pp[$1]=$2; r[$1]=$3; c[$1]=$4; n[$1]=$5}
    END{ tree[root]=1; do { ch=0; for (q in pp) if (!(q in tree) && (pp[q] in tree)) {tree[q]=1; ch=1} } while (ch)
         for (q in tree) if (q in r) {R+=r[q]; C+=c[q]; N+=n[q]; P++}
         print t"\t"R"\t"C"\t"N"\t"P }' >> "$p.samples.tsv"
  sleep 5
done
set -x
rc=0; wait "$pid" || rc=$?
echo "[$(date -Is)] end $name exit $rc" | tee -a "$p.log"
wall=$(grep 'Elapsed (wall clock)' "$p.time" | awk '{print $NF}')
maxrss=$(grep 'Maximum resident set size' "$p.time" | awk '{print $NF}')
user=$(grep 'User time' "$p.time" | awk '{print $NF}')
sys=$(grep 'System time' "$p.time" | awk '{print $NF}')
treepeak=$(awk 'NR>1 && $2>m {m=$2} END{print m+0}' "$p.samples.tsv")
du_out=$(du -sb "$out" | cut -f1)
echo -e "name\texit\twall\tuser_s\tsys_s\tmaxrss_kib_single\tpeak_tree_rss_kib\toutdir_bytes\n$name\t$rc\t$wall\t$user\t$sys\t$maxrss\t$treepeak\t$du_out" | tee "$p.summary.tsv"
exit "$rc"
