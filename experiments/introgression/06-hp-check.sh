#!/bin/bash
# Which yeast11 AIS haplotype is ScRAP HP2: total bp and number of N runs per haplotype, to compare with ScRAP Supp. Table 1
# (AIS_HP1 12,022,902 bp, 1 gap; AIS_HP2 11,443,056 bp, 7 gaps).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start HP check on $FA"
for H in AIS#1 AIS#2; do
  log "$H: $(grep -c "^$H#" $FA.fai) contigs, $(grep "^$H#" $FA.fai | awk '{s+=$2} END{print s}') bp"
done
python3 - $FA <<'PY'
import re, sys, collections
runs, nbp, name = collections.Counter(), collections.Counter(), None
seq = []
def flush():
    if name and name.startswith("AIS#"):
        h = "#".join(name.split("#")[:2]); s = "".join(seq).upper()
        for m in re.finditer("N+", s):
            runs[h] += 1; nbp[h] += len(m.group())
for line in open(sys.argv[1]):
    if line.startswith(">"):
        flush(); name = line[1:].split()[0]; seq = []
    else:
        seq.append(line.strip())
flush()
for h in ("AIS#1", "AIS#2"):
    print("%s: %d N runs, %d N bp" % (h, runs[h], nbp[h]))
PY
log "end HP check"
