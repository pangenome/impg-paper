#!/usr/bin/env bash
# vcfwave peak memory per build, thread options and input, sequential runs: GNU time -v, record count and md5 of the full stdout.
# Each RUN is LABEL,VCFWAVE,THREAD_OPTIONS,ENV (ENV optional, e.g. MALLOC_ARENA_MAX=1); other options as Fig. 3d (--quiet -p 0,19,39,3,39,3).
# Usage: 02-runs.sh OUT_TSV "RUN ..." INPUT.vcf ...   (stdout goes to OUT_DIR/out.vcf, overwritten by each run)
set -euxo pipefail
export TZ=CET-1   # the laptop zone (CET, UTC+1)
O=$1; R=$2; shift 2
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; D=$(dirname "$O")/tv; mkdir -p "$D"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 02-runs: host $(hostname), nproc $(nproc), load $(cut -d' ' -f1-3 /proc/loadavg), runs $R, inputs $*"
[ -e "$O" ] || printf 'label\tinput\tthread_options\tenv\twall_s\tmax_rss_kB\texit\toutput_records\toutput_md5\n' > "$O"
for f in "$@"; do for r in $R; do
  IFS=, read -r L V TO E <<< "$r"; i=$(basename "$f" .vcf); tv=$D/$L.$i.${TO// /}.${E:-none}.time
  log "run $L ($V, md5 $(md5sum < "$V" | cut -c1-12)) on $i ($(grep -vc '^#' "$f") records), $TO, env ${E:-none}, load $(cut -d' ' -f1 /proc/loadavg)"
  env $E $TIME -v -o "$tv" "$V" ${TO//_/ } --quiet -p 0,19,39,3,39,3 "$f" > "$D/out.vcf"
  e=$(awk -F': ' '/Exit status/ {print $2}' "$tv"); m=$(awk -F': ' '/Maximum resident/ {print $2}' "$tv")
  w=$(awk -F': ' '/Elapsed \(wall/ {n = split($2, a, ":"); s = 0; for (k = 1; k <= n; k++) s = s * 60 + a[k]; print s}' "$tv")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $L $i "$TO" "${E:-none}" $w $m $e $(grep -vc '^#' "$D/out.vcf") $(grep -v '^##vcfwave\|^##commandline' "$D/out.vcf" | md5sum | cut -c1-12) | tee -a "$O"
done; done
log "end 02-runs"
