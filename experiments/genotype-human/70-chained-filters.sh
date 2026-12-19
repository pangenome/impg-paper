#!/usr/bin/env bash
# After pafchainer, do wfmash-like length or identity filters remove the repeat hits that make bridges without losing homology or inversions?
# yeast12nd chrV, octopus07, 32 threads, --deterministic. Input: the PAFs of 66-yeast-bridges.sh (default = FastGA from impg align, chained =
# 60-paf-chain-tags.py 1000 10000 + pafchainer 1a3e682). Filters on the chained PAF: query aligned length (col 4 - col 3) >= 5 kb or 15 kb,
# identity (col 10 / col 11, matches over block length) >= 0.85 or 0.90, and the 4 combinations. Each PAF is checked with pafcheck.
# Per PAF: records, unaligned bp per sequence (69-paf-unaligned.py). Per setting 2 graphs from `impg graph -a PAF --no-filter`: impg main
# 32933b8 (paths spell input, bridges.py S288C 5 kb on chrV and on 80,768-251,170, bridges joining the 2 chromosome ends = min_pos <= 30 kb
# and max_pos >= 553,092, largest LV=0 site of impg gfa2vcf) and the inversion-keeping prototype impg-invfull-b983f53 (invgraph.py: SyRI INV
# calls kept inverted of 70; its sweepga flank rescue does not run with -a). Path steps with no L line are added before gfa2vcf (68).
# Usage: 70-chained-filters.sh SCRIPTDIR   Output: $W/filters/<setting>/ and $W/filters/filters.tsv
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
S=$(readlink -f "$1"); T=32; G=$S/genotype-human; IC=$S/indel-concordance
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
PAFCHECK=/gnu/store/1lcgk7cf1s53gbd1m27qfxrd74dljgfz-pafcheck-github-0.1.0-6aad6af/bin/pafcheck
F=/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in/chrV.fa.gz; B=/scratch/guarracino/tmp/impg-paper/pafchainer-bridges; W=$B/filters
TRUTH=$IC/results/filter-paths/invtruth/truth.tsv; REFP=S288C#0#chrV; WA=80768; WB=251170
declare -A BIN=([main]=/moosefs/guarracino/tools/impg-main-32933b8 [inv]=/moosefs/guarracino/tools/impg-invfull-b983f53)
SETTINGS=(default:0:0 chained:0:0 L5k:5000:0 L15k:15000:0 I85:0:0.85 I90:0:0.90 L5k_I85:5000:0.85 L5k_I90:5000:0.90 L15k_I85:15000:0.85 L15k_I90:15000:0.90)
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W; cd $W
log "start: host $(hostname), main $(cat ${BIN[main]}/BUILD.txt), inv $(cat ${BIN[inv]}/BUILD.txt), scripts $S ($(cat $S/COMMIT)), settings ${SETTINGS[*]}"
echo "0697a49b18a2063053b81a545f5c1651  $F" | md5sum -c
zcat $F > chrV.fa; samtools faidx chrV.fa
: > rows.tsv; : > unaligned.tsv
for st in "${SETTINGS[@]}"; do
  IFS=: read -r n ml mi <<< "$st"; D=$W/$n; mkdir -p $D
  src=$B/chained.paf; [ $n = default ] && src=$B/default.paf
  awk -F'\t' -v ml=$ml -v mi=$mi '$4 - $3 >= ml && $10 / $11 >= mi' $src > $D/in.paf
  rc=0; $PAFCHECK -q $F -p $D/in.paf -e report > $D/pafcheck.log 2>&1 || rc=$?
  log "$n: $(wc -l < $D/in.paf) of $(wc -l < $src) records kept (length >= $ml, identity >= $mi), pafcheck exit $rc"; [ $rc -eq 0 ]
  python3 -I $G/69-paf-unaligned.py chrV.fa.fai $D/in.paf $n | tail -n +2 >> unaligned.tsv
  for b in main inv; do
    [ -s $D/$b.gfa ] || PATH=${BIN[$b]}:$PATH ${BIN[$b]}/impg graph -a $D/in.paf --no-filter --sequence-files $F -g $D/$b.gfa --temp-dir $D --deterministic -t $T > $D/$b.graph.log 2>&1
    python3 -I $G/68-gfa-missing-links.py $D/$b.gfa $D/$b.linked.gfa 2> $D/$b.links.log
    [ -s $D/$b.vcf ] || ${BIN[$b]}/impg gfa2vcf -g $D/$b.linked.gfa -r $REFP -o $D/$b.vcf -t $T > $D/$b.gfa2vcf.log 2>&1
    python3 -I $S/yeast235/gfa_check.py $D/$b.gfa $F > $D/$b.check.tsv 2> $D/$b.check.log
    python3 -I $IC/bridges.py $D/$b.gfa $REFP 5000 1 600000 > $D/$b.bridges.all.tsv 2> $D/$b.bridges.all.log
    python3 -I $IC/bridges.py $D/$b.gfa $REFP 5000 $WA $WB > $D/$b.bridges.win.tsv 2> $D/$b.bridges.win.log
    python3 -I $IC/sitewin.py $WA $WB $D/$b.vcf > $D/$b.sitewin.tsv
    python3 -I $IC/invgraph.py $D/$b.gfa $D/$b.vcf $TRUTH $n > $D/$b.invgraph.tsv 2> $D/$b.invgraph.log
    r=$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' $n $b "$(wc -l < $D/in.paf)" "$(tail -1 $D/$b.check.tsv | cut -f2,8,9)" \
      "$(awk '{print $2}' $D/$b.links.log | tail -1)" "$(awk '{print $1}' $D/$b.bridges.all.log)" "$(awk '{print $1}' $D/$b.bridges.win.log)" \
      "$(awk -F'\t' 'NR > 1 && $4 <= 30000 && $5 >= 553092' $D/$b.bridges.all.tsv | wc -l)" "$(awk -F'\t' 'NR > 1 && $6 > m {m = $6} END {print m + 0}' $D/$b.bridges.all.tsv)" \
      "$(tail -1 $D/$b.sitewin.tsv | cut -f4,5)" "$(awk -F'\t' 'NR > 1 && $3 == "INV" && $12 == "inverted"' $D/$b.invgraph.tsv | wc -l)")
    echo "$r" >> rows.tsv; log "$n $b: $r"
  done
done
{ printf 'setting\tbuild\trecords\tnodes\tpaths_equal\tpaths_differ\tmissing_links_added\tbridges\tbridges_window\tbridges_chr_ends\tbridge_max_span\tlv0_max_ref\tlv0_max_pos\tinv_inverted_of_70\n'; cat rows.tsv; } > filters.tsv
# unaligned bp per haplotype (sample#hap) and setting, wide
python3 -I - unaligned.tsv > unaligned.wide.tsv <<'EOF'
import sys, collections
d = collections.OrderedDict(); hs = []
for l in open(sys.argv[1]):
    n, s, ln, u = l.rstrip('\n').split('\t'); h = s.rsplit('#', 1)[0]
    d.setdefault(n, collections.Counter())[h] += int(u); hs.append(h) if h not in hs else None
print('setting\t' + '\t'.join(hs))
for n, c in d.items(): print(n + '\t' + '\t'.join(str(c[h]) for h in hs))
EOF
cat filters.tsv unaligned.wide.tsv >&2
log "end"; echo 0 > run.done
