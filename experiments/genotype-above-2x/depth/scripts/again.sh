#!/usr/bin/env bash
# Read tables without the reads that have no mate (reads.py), the check with the plain program, and the scans that decide the parameters. Tables with these reads: cache/reads/INPUT.all
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/depth; n=$1; cd "$D/scripts"; t="$D/tables"
for i in impgd impgw syngk syng; do [ -d "$D/cache/reads/$i.all" ] || mv "$D/cache/reads/$i" "$D/cache/reads/$i.all"; python reads.py $i "$n" cmrg-1X cmrg-2X cmrg-5X cmrg-hprc > "$D/logs/reads.$i.pairs.tsv"; done
python slow.py impgd cmrg-1X 4 chr17_81527763_81537763 chr8_143204801_143220980 chr11_5243656_5256280
python slow.py impgw cmrg-5X 2 chr16_46689018_46699019
python slow.py syng cmrg-1X 3 chr17_81527763_81537763 chr8_143204801_143220980
python slow.py impgd cmrg-hprc 1 chr17_81527763_81537763
python fit.py impgd cmrg-hprc "$n" > $t/fit.impgd.30X.tsv
python leff2.py impgd "$n" > $t/leff2.impgd.tsv; python leff2.py impgd "$n" loo > $t/leff2.loo.impgd.tsv
python dec.py impgd "$n" > $t/dec.impgd.tsv; python dec.py impgd "$n" loo > $t/dec.loo.impgd.tsv
python synggrid.py "$n" > $t/synggrid.tsv; python synggrid.py "$n" loo > $t/synggrid.loo.tsv
