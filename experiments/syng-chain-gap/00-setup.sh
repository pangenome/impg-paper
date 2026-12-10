#!/usr/bin/env bash
# Inputs on octopus01 (copied from lambda01 by the caller, checked by sha256) and the allele regions: 4 Fig. 2 regions + 10 wfmash SVs.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 00-setup"
sha256sum $D/syng/* $FA $D/paf/*.paf | tee $W/inputs.sha256
awk -F'\t' '$5=="tile"' $WIN | wc -l | grep -qx 129
# Fig. 2 regions: S288C#0 gene span + 5 kb flanks, from experiments/fig2-region/summary.regions.tsv (impg 31fd618).
python3 $S/find_svs.py $D/paf/wfmash.paf 5000 10000 10 "S288C#0#chrVIII:208042-238213,S288C#0#chrIV:522366-551182,S288C#0#chrXII:464291-486338,S288C#0#chrVII:1065456-1083832" > $W/svs.tsv 2> $W/svs.log
{ printf 'name\tquery\tkind\tother_hap\texpected\ts288c_indel_bp\tother_indel_bp\n'
  printf 'CUP1\tS288C#0#chrVIII:208042-238213\tfig2\tall\tNA\tNA\tNA\n'
  printf 'ENA\tS288C#0#chrIV:522366-551182\tfig2\tall\tNA\tNA\tNA\n'
  printf 'ASP3\tS288C#0#chrXII:464291-486338\tfig2\tall\tNA\tNA\tNA\n'
  printf 'MAL1\tS288C#0#chrVII:1065456-1083832\tfig2\tall\tNA\tNA\tNA\n'
  tail -n +2 $W/svs.tsv | awk -F'\t' -v OFS='\t' '{print $1, $2, "sv", $3, $4, $5, $6}'
} > $W/regions.tsv
cat $W/regions.tsv
[ "$(tail -n +2 $W/regions.tsv | wc -l)" -eq 14 ]
log "end 00-setup"
