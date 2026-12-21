#!/usr/bin/env bash
# Download ENA fastq files in 16 parallel byte ranges (one EBI connection gives about 0.5 MB/s on lambda01), check the ENA md5,
# then move each file into OUT_DIR. SIZE and MD5 from the ENA filereport (fastq_bytes, fastq_md5). Usage: fetch.sh OUT_DIR URL=MD5=SIZE ...
set -euxo pipefail
OUT=$1; shift
log() { echo "[$(date -Is)] $*" >&2; }
for um in "$@"; do
  IFS== read -r u want size <<< "$um"; f=$OUT/$(basename "$u"); tmp=$OUT/.part.$(basename "$u")
  if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ]; then log "$f: present, md5 ok"; continue; fi
  mkdir -p "$tmp"; n=16; c=$(( (size + n - 1) / n ))
  log "$u: $size bytes, $n ranges of $c"
  get() {   # one range, fresh curl per try (no curl --retry, which can leave mixed bytes), kept only when its size is right
    local i=$1 a=$2 b=$3 k
    for k in $(seq 1 30); do
      curl -fsS -r $a-$b -o "$tmp/$i.try" "$u" && [ "$(stat -c %s "$tmp/$i.try")" = $((b - a + 1)) ] && { mv "$tmp/$i.try" "$tmp/$i"; return 0; }
      log "$u: range $i try $k failed"; sleep 10
    done
    return 1
  }
  pids=()
  for i in $(seq 0 $((n - 1))); do
    a=$((i * c)); b=$(( (i + 1) * c - 1 )); [ $b -lt $size ] || b=$((size - 1))
    [ -f "$tmp/$i" ] && [ "$(stat -c %s "$tmp/$i")" = $((b - a + 1)) ] && continue   # range already complete (a rerun resumes)
    get $i $a $b & pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p; done
  for i in $(seq 0 $((n - 1))); do
    a=$((i * c)); b=$(( (i + 1) * c - 1 )); [ $b -lt $size ] || b=$((size - 1))
    [ "$(stat -c %s "$tmp/$i")" = $((b - a + 1)) ] || { log "$u: range $i has $(stat -c %s "$tmp/$i") bytes, expected $((b - a + 1))"; exit 1; }
  done
  for i in $(seq 0 $((n - 1))); do cat "$tmp/$i"; done > "$tmp/all"
  got=$(md5sum "$tmp/all" | cut -d' ' -f1)
  [ "$got" = "$want" ] || { log "$u: md5 $got, ENA $want"; exit 1; }
  mv "$tmp/all" "$f"; rm "$tmp"/[0-9]*; rmdir "$tmp"
  log "$f: $size bytes, md5 ok"
done
