#!/usr/bin/env bash
# Y4: variants by type of the Fig. 3 VCFs (fig3-impg-main): chrV strict vcfbub of impg 69a9964 (Fig. 3d) and the 5 region VCFs of impg 71b79f3 at -d 25k (Fig. 3e).
# Usage: y4-run.sh   (on octopus07; reads only, writes y4.types.tsv in the working directory)
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; N=$W/chrV/strict-vcfbub/norm; R=/scratch/guarracino/tmp/impg-paper/d25k-fig2and3/early25k/region; H=$(dirname "$(readlink -f "$0")")
echo "[$(date '+%F %T %Z')] start y4-run on $(hostname)" >&2
md5sum $N/impg.strict.vcf $N/pggb.lv0.strict.vcf $R/*.vcf >&2
a=(chrV.strict.impg $N/impg.strict.vcf chrV.strict.pggb $N/pggb.lv0.strict.vcf)
for r in ACT1 ASP3 CUP1 ENA MAL1; do a+=(region.$r.impg $R/$r.vcf); done
python3 -I "$H/y4-types.py" "${a[@]}" > y4.types.tsv
cat y4.types.tsv >&2
echo "[$(date '+%F %T %Z')] end y4-run" >&2
