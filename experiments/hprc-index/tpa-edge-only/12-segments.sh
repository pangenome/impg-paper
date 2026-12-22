#!/usr/bin/env bash
# octopus09: border segments aligned per query and their mean length, from the --approximate debug log
R=/scratch/guarracino/tmp/impg-paper/hprc-index; O=$R/tpaoff; cd $R/tpaedge; X=/moosefs/guarracino/tools/impg-tpaedge3/impg
one() { r=$(awk -F'\t' -v i=$1 '$1==i{print $3":"$4"-"$5}' $R/lists/regions.tsv)
 $X query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt -r $r --no-merge -o bed --approximate -t 1 -v 2 2>&1 >/dev/null | grep "Refinement \[" | python3 -c "
import sys,re
seg=[];one=two=more=0;al=0
for l in sys.stdin:
    q=int(re.search(r'query \d+-\d+ \(Δ(\d+)\)',l).group(1)); n=int(re.search(r'segs=(\d+)',l).group(1)); seg.append(q/n); one+=n==1; two+=n==2; more+=n>2; al+=min(n,2)
s=sorted(seg); print('$1','alignments',len(s),'one segment',one,'two',two,'more',more,'| segments aligned',al,'| mean segment bp: median',round(s[len(s)//2]),'p90',round(s[int(.9*len(s))]),'| bp aligned ~',round(sum(min(2,1 if i<0 else 2)*x for i,x in enumerate(s))/1e6,1),'Mb max')" ; }
for i in 10000_000 1000000_000 1000000_003 1000000_008 10000000_000; do one $i & done; wait
