#!/usr/bin/env bash
# octopus07: same outputs from impg 9d150ec (old), main and the TPA branch, and with 1 and 32 threads.
# yeast12: FastGA PAF, FastGA TPA, FastGA + wfmash TPA. sub48: FastGA PAF, 5 regions and the 7,191 regions of syng-vs-paf-settings.
# Usage: 02-equal.sh   (md5 per output in $N/equal/md5.tsv)
set -euxo pipefail
source $(dirname $0)/config.sh
E=$N/equal; mkdir -p $E; I=$N/input; MD=$E/md5.tsv; TT=$E/time.tsv
while [ ! -e $N/build-${MAIN:0:7}.done ] || [ ! -e $N/build-${TPAB:0:7}.done ]; do sleep 30; done
echo -e "binary\tinput\toutput\tmd5\trows" > $MD; echo -e "binary\tinput\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb" > $TT
t() { local b=$1 i=$2 s=$3 rc=0; shift 3; $TIME -f '%e\t%U\t%S\t%M' -o $E/time.tmp "$@" || rc=$?
  echo -e "$b\t$i\t$s\t$rc\t$(tail -1 $E/time.tmp)" >> $TT; log "$b $i $s exit $rc" >&2; return $rc; }
for b in old main tpab; do
  B=${BIN[$b]}; D=$E/$b; mkdir -p $D/aln $D/out; log "$b: $($B --version)"
  for f in y12.paf y12.fastga.tpa y12.wfmash.tpa sub48.paf; do ln -sfn $I/$f $D/aln/$f; done
  printf '%s\n' $D/aln/y12.paf > $D/paf.txt; printf '%s\n' $D/aln/y12.fastga.tpa > $D/tpa1.txt; printf '%s\n' $D/aln/y12.{fastga,wfmash}.tpa > $D/tpa2.txt; printf '%s\n' $D/aln/sub48.paf > $D/sub48.txt
  for i in paf tpa1 tpa2 sub48; do
    FA=$I/yeast12.fa; RG=$I/y12.candidates.bed; TL=$I/y12.tiles.bed; [ $i = sub48 ] && { FA=$I/sub48.fa; TL=$I/sub48.regions.bed; }
    t $b $i index $B index --alignment-list $D/$i.txt -i $D/$i.impg --sequence-files $FA -t 32 > $D/$i.index.log 2>&1
    s=(--alignment-list $D/$i.txt -i $D/$i.impg --sequence-files $FA)
    while IFS=$'\t' read -r c a e n x; do
      r=$c:$a-$e; p=$D/out/$i.$n
      for th in 1 32; do for d in 10k 25k; do
        t $b $i $n.bed.d$d.t$th $B query "${s[@]}" -r $r -d $d -o bed -t $th > $p.d$d.t$th.bed 2>> $p.log
        t $b $i $n.gfa.d$d.t$th $B query "${s[@]}" -r $r -d $d -o gfa --deterministic --force-large-region -O $p.d$d.t$th -t $th >> $p.log 2>&1
      done; done
      t $b $i $n.paf $B query "${s[@]}" -r $r -d 0 -o paf -t 32 > $p.paf 2>> $p.log
      t $b $i $n.bedpe $B query "${s[@]}" -r $r -d 0 -o bedpe -t 32 > $p.bedpe 2>> $p.log
      t $b $i $n.refine $B refine "${s[@]}" -r $r -d 25k --pansn-mode haplotype --support-output $p.support.bed -t 32 > $p.refine.tsv 2>> $p.log
      for d in 10k 25k; do t $b $i $n.similarity.d$d $B similarity "${s[@]}" -r $r -d $d --gfa-engine poa --delim '#' --delim-pos 2 -t 32 > $p.d$d.similarity.tsv 2>> $p.log; done
    done < $RG
    if [ $i = sub48 ]; then
      t $b $i regions $B query "${s[@]}" -b $TL -d 25k -o bed -t 32 > $D/out/$i.regions.bed 2> $D/out/$i.regions.log
      t $b $i regions.refine $B refine "${s[@]}" -b $TL -d 25k --max-extension 0 --pansn-mode haplotype --support-output $D/out/$i.regions.support.bed -t 32 > $D/out/$i.regions.refine.tsv 2>> $D/out/$i.regions.log
    else t $b $i tiles.x $B query "${s[@]}" -b $TL -d 0 -x -m 2 -o bed -t 32 > $D/out/$i.tiles.x.bed 2> $D/out/$i.tiles.log; fi
  done
  (cd $D/out; for f in $(ls | grep -v '\.log$' | sort); do echo -e "$b\t${f%%.*}\t${f#*.}\t$(md5sum < $f | cut -c1-32)\t$(wc -l < $f)"; done) >> $MD
done
python3 -I - $MD <<'P' | tee $E/summary.txt
import sys
r = {tuple(l.rstrip("\n").split("\t")[:3]): l.rstrip("\n").split("\t")[3] for l in list(open(sys.argv[1]))[1:]}
def cmp(name, pairs):
    p = list(pairs); bad = [a for a, b in p if r[a] != r.get(b)]
    print(f"{name}: {len(p) - len(bad)} identical of {len(p)}", *("  differs: " + " ".join(x) for x in bad), sep="\n")
for b in ("main", "tpab"): cmp(f"old vs {b}", ((k, (b,) + k[1:]) for k in r if k[0] == "old"))
cmp("1 vs 32 threads", ((k, (k[0], k[1], k[2].replace(".t1.", ".t32."))) for k in r if ".t1." in k[2]))
for b in ("old", "main", "tpab"): cmp(f"{b}: PAF vs TPA", ((k, (b, "tpa1", k[2])) for k in r if k[:2] == (b, "paf")))
P
touch $N/02.done; log done
