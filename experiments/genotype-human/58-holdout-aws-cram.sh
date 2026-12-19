#!/usr/bin/env bash
# Holdout reads, second source (2026-12-19): 8 of 10 EBI downloads (aria2c, 4 connections) had the right size and a wrong md5,
# and EBI later served 0.2-0.6 MB/s with dropped connections. This script downloads the CRAM and CRAI with one curl stream from the
# 1000 Genomes AWS open-data mirror (s3://1000genomes, same files), then runs 53-holdout-reads.sh, whose 01-download.sh step keeps
# the md5 check against the 1000 Genomes sequence index and stops on a mismatch.
# Usage: 58-holdout-aws-cram.sh SAMPLE THREADS CPUS   (lambda01)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
s=$1; T=$2; CPUS=$3; A=https://1000genomes.s3.amazonaws.com
k=$(grep "/$s.final.cram$" "$RES/1000G.hprcy1.txt" | grep -o 'ERR[0-9]*/'"$s"'.final.cram')
key=""; for p in 1000G_2504_high_coverage/data 1000G_2504_high_coverage/additional_698_related/data; do
  curl -sfI "$A/$p/$k" > /dev/null && { key=$p/$k; break; }; done
[ -n "$key" ] || { log "$s: $k not on $A"; exit 1; }
cd "$CRAM"; [ ! -e "$s.final.cram" ] || { log "$s: $CRAM/$s.final.cram exists, remove it first"; exit 1; }
log "start $s: $A/$key"
for x in "" .crai; do timed "$DL/download.tsv" "$s.final.cram$x.aws" curl -sS --retry 20 --retry-all-errors -o "$s.final.cram$x.part" "$A/$key$x"; mv "$s.final.cram$x.part" "$s.final.cram$x"; done
log "$s: $(stat -c %s "$s.final.cram") bytes from AWS"
bash "$S0/53-holdout-reads.sh" "$s" "$T" "$CPUS"
