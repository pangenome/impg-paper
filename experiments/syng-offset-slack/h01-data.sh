#!/usr/bin/env bash
# Human set (human5): CHM13 chr1, chr9, chr19, chrX plus the same chromosomes of HG002 paternal (HG002#1) and maternal (HG002#2) and of
# HG00097 hap1 (HG00097#1) and HG01346 paternal (HG01346#1) (HPRC r2), all from the HPRC r2 AGC archive. HPRC contigs are assigned to the CHM13 chromosome with most
# aligned matches in the HPRC r2 PAF whose target is CHM13 (chm13v2.0_maskedY_rCRS.fa.PanSN.merged.paf.gz), and renamed HAP#chrN_k (k by length).
# CHM13 annotations (censat v2.1, SDs, RepeatMasker) from the public T2T bucket. Then: syng index (impg main), FastGA all-vs-all with impg align.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
AGC=/moosefs/guarracino/tools/agc-3.2_x64_linux/agc
A=/moosefs/laurap/hprc/HPRC_r2_assemblies_0.6.1.agc
PAFS=/moosefs/guarracino/tracepoints/hprcv2-25k-pafs
H=$D/human; mkdir -p $H $W/idx/human5
CHRS="chr1 chr9 chr19 chrX"
log "start h01-data: $AGC $A, chromosomes $CHRS"
ls -la $A
# CHM13 and HG002 carry chromosome names
$AGC getset $A chm13v2.0_maskedY_rCRS.fa.PanSN | awk -v keep="$CHRS" 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) K["CHM13#0#"k[i]]} /^>/{split(substr($0,2),f," "); p=(f[1] in K); if(p) print ">"f[1]; next} p' > $H/CHM13.fa
for t in mat_MT:M:2 pat:P:1; do
  set=${t%%:*}; r=${t#*:}; hl=${r%%:*}; hn=${r#*:}
  $AGC listctg $A hg002v1.1.$set.PanSN | head -3
  $AGC getset $A hg002v1.1.$set.PanSN | awk -v keep="$CHRS" -v hn=$hn 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) K["HG002#"hn"#"k[i]]} /^>/{split(substr($0,2),f," "); keep_=(f[1] in K); if(keep_) print ">"f[1]; next} keep_' > $H/HG002-$hn.fa
  # HG002 is male: the paternal haplotype (HG002#1) has no chrX
  log "HG002#$hn: $(grep '>' $H/HG002-$hn.fa | tr '\n' ' ')"
  for c in chr1 chr9 chr19; do grep -q "^>HG002#$hn#$c\$" $H/HG002-$hn.fa || { log "ERROR: HG002#$hn lacks $c"; exit 1; }; done
done
[ -s $H/chm13-target.assign.tsv ] || zcat $PAFS/chm13v2.0_maskedY_rCRS.fa.PanSN.merged.paf.gz | awk -F'\t' '$1 ~ /^(HG00097#1|HG01346#1)#/ && $6 ~ /^CHM13#0#chr/ {split($6,t,"#"); m[$1"\t"t[3]] += $10} END{for(k in m) print k"\t"m[k]}' | sort -k1,1 -k3,3nr | awk -F'\t' '!s[$1]++' > $H/chm13-target.assign.tsv
for t in HG00097_hap1:HG00097#1 HG01346_pat:HG01346#1; do
  s=${t%%:*}; hp=${t#*:}; grep "^$hp#" $H/chm13-target.assign.tsv > $H/$s.assign.tsv
  [ "$($AGC listctg $A ${s}_hprc_r2_v1.0.1 | sed -n 2p | awk '{print $1}' | cut -d'#' -f1,2)" = "$hp" ] || { log "ERROR: AGC set $s does not hold $hp"; exit 1; }
  log "$s: $(wc -l < $H/$s.assign.tsv) contigs with CHM13 alignments; per assigned chromosome (contigs): $(awk -v keep="$CHRS" 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) K[k[i]]} ($2 in K){c[$2]++} END{for(x in c) printf "%s=%d ", x, c[x]}' $H/$s.assign.tsv)"
  $AGC getset $A ${s}_hprc_r2_v1.0.1 > $H/$s.all.fa
  [ -s $H/$s.all.fa ] || { log "ERROR: empty AGC extraction for $s"; exit 1; }
  python3 - $H/$s.all.fa $H/$s.assign.tsv "$CHRS" $H/$s.fa $H/$s.rename.tsv <<'PY'
import sys
fa, asg, chrs, out, ren = sys.argv[1], sys.argv[2], set(sys.argv[3].split()), sys.argv[4], sys.argv[5]
A = {l.split("\t")[0]: l.split("\t")[1] for l in open(asg)}
seqs = {}; name = None
for l in open(fa):
    if l.startswith(">"): name = l[1:].split()[0]; seqs[name] = []
    else: seqs[name].append(l.strip())
keep = sorted(((A[n], -sum(map(len, s)), n) for n, s in seqs.items() if A.get(n) in chrs))
k = {}; o = open(out, "w"); r = open(ren, "w")
for c, negl, n in keep:
    k[c] = k.get(c, 0) + 1; new = "#".join(n.split("#")[:2]) + f"#{c}_{k[c]}"
    o.write(f">{new}\n{''.join(seqs[n])}\n"); r.write(f"{n}\t{new}\t{-negl}\n")
print(f"{fa}: {len(seqs)} contigs, kept {len(keep)} assigned to {sorted(chrs)}, {sum(-x[1] for x in keep)} bp, dropped {len(seqs)-len(keep)}", file=sys.stderr)
PY
  rm $H/$s.all.fa
done
cat $H/CHM13.fa $H/HG002-1.fa $H/HG002-2.fa $H/HG00097_hap1.fa $H/HG01346_pat.fa > $D/human5.fa
samtools faidx $D/human5.fa
awk -F'\t' '{split($1,p,"#"); h=p[1]"#"p[2]; n[h]++; b[h]+=$2} END{for(h in n) print h"\t"n[h]" contigs\t"b[h]" bp"}' $D/human5.fa.fai | sort
for f in chm13v2.0_censat_v2.1.bed chm13v2.0_SD.bed chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed; do
  [ -s $H/$f ] || aws s3 cp --no-sign-request --only-show-errors s3://human-pangenomics/T2T/CHM13/assemblies/annotation/$f $H/$f
  log "$f: $(wc -l < $H/$f) lines"
done
log "start syng index human5"
python3 $S/timed.py $W/logs/index.stats human5 $W/logs/index-human5.out $W/logs/index-human5.err taskset -c 0-63 $IMPG_MAIN syng -f $D/human5.fa -o $W/idx/human5/human5.syng -t 32 -v 1
log "end syng index human5: $(du -cb $W/idx/human5/human5.syng.* | tail -1 | cut -f1) bytes; $(tail -1 $W/logs/index.stats)"
# FastGA all pairs with impg align, once per format (FastGA is deterministic: experiments/yeast235 got the same records in every run)
for fmt in paf tpa; do
  log "start FastGA all-vs-all (impg align --format $fmt)"
  mkdir -p $W/align/human5/$fmt
  python3 $S/timed.py $W/logs/align.stats human5_$fmt $W/logs/align-human5-$fmt.out $W/logs/align-human5-$fmt.err taskset -c 0-63 $IMPG_MAIN align --sequence-files $D/human5.fa --format $fmt --aligner fastga --sparsify none -o $W/align/human5/$fmt/aln --temp-dir $W/tmp -t 32 -v 2
  find $W/align/human5/$fmt/aln -type f -printf '%s\t%p\n' | sort -k2
  log "end FastGA $fmt: $(tail -1 $W/logs/align.stats)"
  f=$W/align/human5/$fmt/aln/alignments.$fmt
  python3 $S/timed.py $W/logs/aln-index.stats human5_$fmt $W/logs/aln-index-human5-$fmt.out $W/logs/aln-index-human5-$fmt.err $IMPG_MAIN index -a $f -i $W/idx/human5/$fmt.impg -t 8
done
log "PAF records: $(wc -l < $W/align/human5/paf/aln/alignments.paf)"
log "end h01-data"
