#!/usr/bin/env bash
# every person: assemblies, recruited reads, own two sequences (copies in the region), whole read set. chk_scan_all.sh PARALLEL
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-reads-check
one() { set -euo pipefail; s=$1; bash chk_scan.sh "$s" asm 1 > "logs/$s.asm.log" 2>&1; [ -s "scan/$s.fasta.done" ] || bash chk_scan.sh "$s" fasta 1 > "logs/$s.fasta.log" 2>&1; ./chk_scan3 "scan/$s.targets" "scan/$s.regions" "scan/$s.copies" fasta "scan/$s.tlist" > "logs/$s.copies.log" 2>&1; bash chk_scan.sh "$s" reads 1 > "logs/$s.reads.log" 2>&1; echo "$(date) $s end"; }
export -f one
(echo HG00438; echo HG00096; echo NA24385; grep -v -x -e HG00438 -e HG00096 -e NA24385 scan/people.txt) | xargs -P "$1" -I{} bash -c "one {}"
echo 0 > scan.done
