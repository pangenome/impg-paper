#!/usr/bin/env bash
# FastGA -l below 51 exits 1 with "Cannot write overlap gather file": alnMin = ALIGN_MIN - 50 <= 0 lets an empty local
# alignment through, its trace is 0 bytes and fwrite(trace, 0, 1) returns 0. Fork 436bdeb (base) against the fix (rlen > 0).
# Each FastGA call on chrV and yeast12 (copies in $G/data): exit code, PAF records, PAF md5, stderr lines.
# Usage: 10-fastga-l0.sh   (on lambda01, after both builds in $G/pangenome and $G/paf-gather-file)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
G=$W/gixfix/gather; D=$G/data; T=$G/fastga-l0.tsv
mkdir -p "$D"; cp "$CHRV" "$D/chrV.fa"; cp "$FA" "$D/yeast12.fa"
printf 'build\tinput\targs\texit\trecords\tmd5\tstderr_lines\n' > "$T"
one() {   # BUILD INPUT ARGS...: FastGA from BUILD, PAF to stdout; the run dir is removed after
  local b=$1 in=$2 rc=0 o; shift 2
  o=$(mktemp -d "$G/run.XXXX"); cd "$o"
  PATH=$G/$b:$PATH numactl --physcpubind="$CPUS" "$G/$b/FastGA" "$@" > o.paf 2> e.txt || rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$b" "$in" "$*" "$rc" "$(wc -l < o.paf)" "$(md5sum < o.paf | cut -c1-32)" "$(awk 'NF {n++} END {print n + 0}' e.txt)" >> "$T"
  log "$b $in $*: exit $rc, $(wc -l < o.paf) records, stderr: $(head -c 200 e.txt)"
  cd "$G"; rm -rf "$o"
}
for in in chrV yeast12; do
  f=$D/$in.fa
  for b in pangenome paf-gather-file; do
    for l in "" -l0 -l1 -l50 -l51 -l100; do
      one "$b" "$in" -f2 -H -T32 $l "$f"
      if [ "$in" = chrV ] || [ -z "$l" ] || [ "$l" = -l0 ]; then one "$b" "$in" -f12 -T32 $l "$f" "$f"; fi
    done
  done
done
log "end 10-fastga-l0"
