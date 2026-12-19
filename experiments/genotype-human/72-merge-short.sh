#!/usr/bin/env bash
# The user's idea: merge only FastGA pieces that overlap or are split by a short indel. 60-paf-chain-tags.py on the FastGA PAF of 66-yeast-bridges.sh
# with max overlap 1 kb, max gap G on each sequence (G = 0: overlapping or adjacent only, 500, 2000) and gaps differing by at most I (100, 250),
# same strand only, then pafchainer 1a3e682. yeast12nd chrV, octopus07, 32 threads, --deterministic. Per setting: pafcheck, records and overlapping
# breaks left (61-paf-validate.py), and 2 graphs from `impg graph -a PAF --no-filter` (impg main 32933b8, prototype impg-invfull-b983f53): paths
# spell input, loop bp (64-gfa-loops.py), bridges (all, 80,768-251,170, chromosome ends), largest LV=0 site (impg gfa2vcf, no vcfwave), SyRI INV
# calls kept inverted of 70 (invgraph.py). Settings none (FastGA PAF) and G10k (gap <= 10 kb, no difference limit) are the references. Usage: 72-merge-short.sh SCRIPTDIR PAFCHAINER   Output: $W/<setting>/, $W/merge.tsv
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
S=$(readlink -f "$1"); PCH=$2; T=32; G=$S/genotype-human; IC=$S/indel-concordance
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
PAFCHECK=/gnu/store/1lcgk7cf1s53gbd1m27qfxrd74dljgfz-pafcheck-github-0.1.0-6aad6af/bin/pafcheck
F=/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in/chrV.fa.gz; B=/scratch/guarracino/tmp/impg-paper/pafchainer-bridges; W=$B/merge
TRUTH=$IC/results/filter-paths/invtruth/truth.tsv; REFP=S288C#0#chrV; WA=80768; WB=251170
declare -A BIN=([main]=/moosefs/guarracino/tools/impg-main-32933b8 [inv]=/moosefs/guarracino/tools/impg-invfull-b983f53)
SETTINGS=(none:-:- G10k:10000:- G0_I100:0:100 G0_I250:0:250 G500_I100:500:100 G500_I250:500:250 G2k_I100:2000:100 G2k_I250:2000:250)
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W; cd $W
log "start: host $(hostname), main $(cat ${BIN[main]}/BUILD.txt), inv $(cat ${BIN[inv]}/BUILD.txt), pafchainer $PCH, scripts $S ($(cat $S/COMMIT)), settings ${SETTINGS[*]}"
echo "0697a49b18a2063053b81a545f5c1651  $F" | md5sum -c
: > rows.tsv
for st in "${SETTINGS[@]}"; do
  IFS=: read -r n g i <<< "$st"; D=$W/$n; mkdir -p $D
  if [ $g = - ]; then cp $B/default.paf $D/in.paf; echo 'records in chains of 2+: 0' > $D/tags.log   # FastGA PAF, no merge
  else
    ia=(); [ $i = - ] || ia=($i)   # G10k = the rule of 66-yeast-bridges.sh (gap <= 10 kb, no gap difference limit)
    python3 -I $G/60-paf-chain-tags.py $B/default.paf 1000 $g "${ia[@]}" > $D/tagged.paf 2> $D/tags.log; cat $D/tags.log >&2
    rm -f $D/tagged.paf.cidx; $PCH -p $D/tagged.paf -q $B/chrV.fa -t $B/chrV.fa --threads $T -o $D/in.paf 2> $D/pafchainer.log
  fi
  rc=0; $PAFCHECK -q $F -p $D/in.paf -e report > $D/pafcheck.log 2>&1 || rc=$?
  log "$n: $(wc -l < $D/in.paf) records, pafcheck exit $rc"; [ $rc -eq 0 ]
  python3 -I $G/61-paf-validate.py $B/chrV.fa $D/in.paf $n > $D/validate.tsv
  for b in main inv; do
    [ -s $D/$b.gfa ] || PATH=${BIN[$b]}:$PATH ${BIN[$b]}/impg graph -a $D/in.paf --no-filter --sequence-files $F -g $D/$b.gfa --temp-dir $D --deterministic -t $T > $D/$b.graph.log 2>&1
    python3 -I $G/68-gfa-missing-links.py $D/$b.gfa $D/$b.linked.gfa 2> $D/$b.links.log
    [ -s $D/$b.vcf ] || ${BIN[$b]}/impg gfa2vcf -g $D/$b.linked.gfa -r $REFP -o $D/$b.vcf -t $T > $D/$b.gfa2vcf.log 2>&1
    python3 -I $S/yeast235/gfa_check.py $D/$b.gfa $F > $D/$b.check.tsv 2> $D/$b.check.log
    python3 -I $G/64-gfa-loops.py $D/$b.gfa $n.$b > $D/$b.loops.tsv
    python3 -I $IC/bridges.py $D/$b.gfa $REFP 5000 1 600000 > $D/$b.bridges.all.tsv 2> $D/$b.bridges.all.log
    python3 -I $IC/bridges.py $D/$b.gfa $REFP 5000 $WA $WB > $D/$b.bridges.win.tsv 2> $D/$b.bridges.win.log
    python3 -I $IC/sitewin.py $WA $WB $D/$b.vcf > $D/$b.sitewin.tsv
    python3 -I $IC/invgraph.py $D/$b.gfa $D/$b.vcf $TRUTH $n > $D/$b.invgraph.tsv 2> $D/$b.invgraph.log
    r=$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' $n $b "$(cut -f2,5 $D/validate.tsv)" "$(tail -1 $D/$b.check.tsv | cut -f2,8,9)" \
      "$(awk '{print $2}' $D/$b.links.log | tail -1)" "$(tail -1 $D/$b.loops.tsv | cut -f7)" "$(awk '{print $1}' $D/$b.bridges.all.log)" "$(awk '{print $1}' $D/$b.bridges.win.log)" \
      "$(awk -F'\t' 'NR > 1 && $4 <= 30000 && $5 >= 553092' $D/$b.bridges.all.tsv | wc -l)" "$(tail -1 $D/$b.sitewin.tsv | cut -f4,5)" \
      "$(awk -F'\t' 'NR > 1 && $3 == "INV" && $12 == "inverted"' $D/$b.invgraph.tsv | wc -l)" "$(grep -o 'records in chains of 2+: [0-9]*' $D/tags.log | grep -o '[0-9]*$')")
    echo "$r" >> rows.tsv; log "$n $b: $r"
  done
done
{ printf 'setting\tbuild\trecords\toverlapping_breaks\tnodes\tpaths_equal\tpaths_differ\tmissing_links_added\tloop_bp\tbridges\tbridges_window\tbridges_chr_ends\tlv0_max_ref\tlv0_max_pos\tinv_inverted_of_70\ttagged_records_in_chains_2plus\n'; cat rows.tsv; } > merge.tsv
cat merge.tsv >&2; log "end"; echo 0 > run.done
