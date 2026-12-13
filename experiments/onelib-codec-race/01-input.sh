#!/usr/bin/env bash
# Rebuild the inputs of the 2026-12-04 PAFtoALN race test (the originals were deleted with lambda01 debug-align on 2026-12-05).
# yeast9.fa = the 9 haplotypes S288C#0 ABA#0 AIC#0 AIS#1 APG#0 ASG#0 AVB#0 CIH#1 CR85#0 from lambda01 input/yeast.fa,
# taken in .fai order as 01-input.sh did then (183 contigs, 108,268,451 bp in notes/memory.md).
# Run from any machine with ssh to lambda01 and $HOST; the FASTA streams through this machine, no work runs here.
set -euxo pipefail
HOST=${HOST:-tux08}; W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}
echo "[$(date '+%F %T %Z')] start 01-input -> $HOST:$W/in/y9.fa"
ssh -o BatchMode=yes lambda01 'set -euo pipefail; IN=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
  printf "%s\n" "S288C#0" "ABA#0" "AIC#0" "AIS#1" "APG#0" "ASG#0" "AVB#0" "CIH#1" "CR85#0" > /tmp/y9.hap.$$
  awk -F"\t" "NR==FNR {k[\$1]; next} {split(\$1,f,\"#\"); if ((f[1] \"#\" f[2]) in k) print \$1}" /tmp/y9.hap.$$ $IN/yeast.fa.fai > /tmp/y9.ctg.$$
  echo "source $(cut -d" " -f1 $IN/yeast.fa.sha256) contigs $(wc -l < /tmp/y9.ctg.$$)" >&2
  samtools faidx $IN/yeast.fa -r /tmp/y9.ctg.$$; rm /tmp/y9.hap.$$ /tmp/y9.ctg.$$' \
 | ssh -o BatchMode=yes $HOST "mkdir -p $W/in && cat > $W/in/y9.fa"
ssh -o BatchMode=yes $HOST "set -euxo pipefail; cd $W/in
  awk '/^>/{n++; s+=0} !/^>/{s+=length(\$0)} END{print \"y9.fa contigs=\" n \" bp=\" s}' y9.fa
  md5sum y9.fa
  awk '/^>/{split(substr(\$1,2),a,\"#\"); f=a[1] \"_\" a[2] \".fa\"} {print > f}' y9.fa
  grep -c '>' AIC_0.fa ASG_0.fa
  export PATH=$W/src/b:\$PATH; B=$W/bin
  for g in y9 AIC_0 ASG_0; do \$B/FAtoGDB.b \$g.fa; done
  /usr/bin/time -f 'FastGA AICxASG wall=%e s' FastGA -1:fg_aic_asg.1aln -T32 AIC_0.fa ASG_0.fa
  /usr/bin/time -f 'FastGA y9xy9 wall=%e s' FastGA -1:fg_y9.1aln -T32 y9.fa y9.fa
  \$B/ALNtoPAF.b -x -T8 fg_aic_asg.1aln > aic_asg.paf
  \$B/ALNtoPAF.b -x -T8 fg_y9.1aln > y9.paf
  wc -l aic_asg.paf y9.paf; md5sum aic_asg.paf y9.paf *.fa"
echo "[$(date '+%F %T %Z')] end 01-input"
