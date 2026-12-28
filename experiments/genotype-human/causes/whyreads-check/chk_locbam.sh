#!/usr/bin/env bash
# the same k-mers counted in the BAM from which Locityper takes its reads (test cmrg-hprc, 38 people). chk_locbam.sh PARALLEL
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-reads-check
one() { set -euo pipefail; s=$1; ./chk_scan3 "scan/$s.targets" "scan/$s.regions" "scan/$s.locbam" reads "/moosefs/guarracino/impg-paper/genotype-human-locityper/cmrg-hprc/reads/$s/realigned.bam" /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/download/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa 1 "scan/$s".asm.hprc* > "logs/$s.locbam.log" 2>&1; echo "$(date) $s end"; }
export -f one
find base/cmrg-hprc -name '*.pkl' -printf '%f\n' | sed 's/\.pkl$//' | sort | xargs -P "$1" -I{} bash -c "one {}"
echo 0 > locbam.done
