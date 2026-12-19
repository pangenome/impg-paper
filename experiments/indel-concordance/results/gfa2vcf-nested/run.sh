#!/usr/bin/env bash
# impg gfa2vcf --max-allele-length L (impg PR branch feat/gfa2vcf-pop-long-sites) on the Fig. 3 chrV graph of impg 69a9964
# (md5 6086fd2f), then the Fig. 3 strict comparison (strict-compare.sh: vcfwave -p 0,19,39,3,39,3, PGGB -p 75 LV=0, minimap2,
# rtg vcfeval per haplotype) and the 380-500 kb evaluation of 44-site108k-eval.sh (mode wave), one L after the other.
# L=0 keeps every site (= before). vcfwave runs through a wrapper that logs seconds and max RSS per call.
# Usage: run.sh IMPGDIR SCRIPTS "L1 L2 ..." [THREADS]   (octopus07; SCRIPTS = a copy of impg-paper/experiments)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
IMPGDIR=$1; S=$2; LS=$3; T=${4:-32}
F=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; W=/scratch/guarracino/tmp/impg-paper/gfa2vcf-nested
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final; GFA=$F/chrV/impg.gfa
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH TMPDIR=$W/tmp
export VW_REAL=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE=/moosefs/guarracino/tmp/impg-paper/gfa2vcf-nested/vcfwave-timed.sh VCFWAVE_OPTS='-p 0,19,39,3,39,3'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/tmp"; cd "$W"
cat > "$VCFWAVE" <<'EOS'   # on /moosefs: /scratch of octopus07 is noexec, so [ -x ] in 01-normalize.sh fails there
#!/usr/bin/env bash
set -euo pipefail
exec python3 -I -c 'import resource, subprocess, sys, time
t = time.time(); r = subprocess.call(sys.argv[2:])
print(f"{time.time() - t:.1f}\t{resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}\t{r}\t{sys.argv[-1]}", file=open(sys.argv[1], "a"))
sys.exit(r)' "$VW_LOG" "$VW_REAL" "$@"
EOS
chmod +x "$VCFWAVE"
log "start run.sh: host $(hostname), $(cat "$IMPGDIR/BUILD.txt"), scripts $S ($(cat "$S/COMMIT")), L '$LS', threads $T"
[ "$(md5sum < "$GFA" | cut -c1-8)" = 6086fd2f ] || { log "GFA md5 is not 6086fd2f"; exit 1; }
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' "$GFA")
for L in $LS; do
  O=$W/L$L; rm -rf "$O"; mkdir -p "$O"; export VW_LOG=$O/vcfwave.tsv
  log "L=$L: gfa2vcf"
  python3 -I -c 'import resource, subprocess, sys, time
t = time.time(); r = subprocess.call(sys.argv[2:], stderr=open(sys.argv[1] + ".log", "w"))
print(f"gfa2vcf\t{time.time() - t:.1f}\t{resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}\t{r}", file=open(sys.argv[1] + ".tsv", "w")); sys.exit(r)' \
    "$O/gfa2vcf" impg gfa2vcf -g "$GFA" -r "$REFP" -o "$O/impg.vcf" -t "$T" --max-allele-length "$L"
  log "L=$L: $(cat "$O/gfa2vcf.tsv"); $(grep 'replaced' "$O/gfa2vcf.log" || echo 'no replacement line'); VCF md5 $(md5sum < "$O/impg.vcf" | cut -c1-8), Fig. 3 VCF md5 $(md5sum < "$F/chrV/impg.vcf" | cut -c1-8)"
  awk -F'\t' '!/^#/ {n++; lv = $8; sub(/.*(^|;)LV=/, "", lv); sub(/;.*/, "", lv); c[lv]++; m = length($4); k = split($5, a, ","); for (i = 1; i <= k; i++) if (length(a[i]) > m) m = length(a[i])
    if (lv == 0 && m > mx) {mx = m; at = $2}; if (lv == 0 && m > 5000) big = big " " $2 "(" m ")"}
    END {printf "records\t%d\nLV0\t%d\nLV1\t%d\nlongest_LV0_allele\t%d at %d\nLV0_alleles_over_5kb\t%s\n", n, c[0], c[1], mx, at, big}' "$O/impg.vcf" > "$O/records.tsv"
  cat "$O/records.tsv" >&2
  bash "$S/indel-concordance/strict-compare.sh" "$O/impg.vcf" "$GFA" "$F/in/$P.S288C.vcf" "$F/in/$P.gfa" "$F/in/chrV.fa.gz" "$REFP" "$O/strict" > "$O/strict.log" 2>&1
  log "L=$L: vcfwave calls (seconds, max RSS kB, exit, input): $(tr '\n' ';' < "$O/vcfwave.tsv")"
  for h in $(cat "$O/strict/hap/haplotypes.txt"); do for c in ti tp; do
    echo -e "$L\t$c\t$h\t$(grep -A2 Threshold "$O/strict/hap/eval/$c.$h/summary.txt" | tail -1 | awk '{print $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7}')"
  done; done > "$O/hap.tsv"
  bash "$S/indel-concordance/44-site108k-eval.sh" "gfa2vcf-nested-L$L" "$O/impg.vcf" "$GFA" wave "$VCFWAVE_OPTS" "$T" > "$O/site.log" 2>&1
  cp "/scratch/guarracino/tmp/impg-paper/site108k/eval/gfa2vcf-nested-L$L/recall.tsv" "$O/site.recall.tsv"
  log "L=$L done"
done
log "end run.sh"
