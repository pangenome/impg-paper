#!/bin/bash
# COSIGT 4b345e6 again on some regions and people, same commands as 54-holdout-run.sh, to keep the reads per node (the benchmark deleted them)
# cosrun.sh index TEST REGION | cosrun.sh sample TEST REGION PERSON -> cos/PANEL/REGION/PERSON.gafpack.gz and PERSON.call.tsv
set -euo pipefail
M=/moosefs/guarracino/impg-paper; B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; Y=$B/rescore/new/why-magnets; CS=$B/genotype-check/cosigt/cosigt_smk/.snakemake/singularity; T=${T:-4}; k=$1; t=$2; r=$3; c=${r%%_*}
case $t in cmrg-hprc) G=$M/genotype-human-new/cmrg-hprc/graphs;; cmrg-hgsvc|cmrg-new) G=$M/genotype-human-new/cmrg-new/graphs;; sv-hprc|sv-new) G=$M/genotype-human-new/sv-new/graphs;; sv-hgsvc) G=$Y/svgraphs;; esac
g=$G/cosigt/$r; O=$Y/cos/$t/$r; mkdir -p "$O"; export APPTAINER_TMPDIR=$Y/tmp TMPDIR=$Y/tmp
run() { local im=$1; shift; apptainer -s exec --no-home --pwd "$O" -B /mnt/nvme3n1,/moosefs -e "$CS/$im.simg" bash -c "set -euo pipefail; $*"; }
BWA=4d9857c95df2fc38b7fb5cb19dfa44be; CB=/opt/bwa-mem2-2.2.1_x64-linux/bwa-mem2.avx2; GFI=1655442057f25b4c19bee3ecfa4e4b76; GAFP=36af7b39399e1547e8f9d9d3f88a9754; COS=0cf15af56abe0fe13162f167347f4640
if [ "$k" = index ]; then [ -s "$O/idx.bwt.2bit.64" ] || run $BWA "$CB index -p $O/idx $g/$r.fasta.gz" > "$O/idx.log" 2>&1; exit 0; fi
s=$4; [ ! -s "$O/$s.call.tsv" ] || exit 0
case $t in cmrg-hgsvc) R=$M/genotype-human-cross/cmrg-hgsvc/recruit;; cmrg-new) R=$M/genotype-human-new/cmrg-new/recruit;; sv-hgsvc) R=$M/genotype-human-sv/recruit;; sv-hprc) R=$M/genotype-human-cross/sv-hprc/recruit;; sv-new) R=$M/genotype-human-new/sv-new/recruit;; cmrg-hprc) R=$B/genotype-human/holdout/recruit;; esac
a="$R/$s/$r.mapped.fa.gz $R/$s/$r.unmapped.fa.gz"; L=$B/genotype-human/cosigt-run/results
case "$t $s" in "cmrg-hprc HG00438"|"cmrg-hprc HG00621"|"cmrg-hprc HG00673"|"cmrg-hprc HG00733"|"cmrg-hprc HG00735") a="$L/samtools/fasta/$s/$c/$r/$r.mapped.fasta.gz $L/kfilt/$s/$c/$r/$r.unmapped.fasta.gz";; esac
ok=0; for x in 500 250 125 62; do run $BWA "cat $a | $CB mem -t $T -p -h 10000 -c $x $O/idx /dev/stdin 2> $O/$s.bwa.log | samtools sort -@ $T -T $O/$s.st | samtools view -T $g/$r.fasta.gz -C -o $O/$s.cram" && { ok=1; break; }; done; [ $ok = 1 ]
run $GFI "samtools view -T $g/$r.fasta.gz $O/$s.cram | gfainject --gfa $g/view/$r.gfa.gz --sam - --alt-hits 10000 2> /dev/null | gzip > $O/$s.gaf.gz"
run $GAFP "gafpack --gfa $g/view/$r.gfa.gz --gaf $O/$s.gaf.gz --len-scale --weight-queries | gzip > $O/$s.gafpack.gz"
run $COS "cosigt -p $g/paths/$r.tsv.gz -g $O/$s.gafpack.gz -c $g/cluster/$r.clusters.json -o $O/$s.out -i $s --ploidy 2 -m $g/paths/$r.mask.tsv" > "$O/$s.cosigt.log" 2>&1
cp "$O/$s.out"/*cosigt_genotype.tsv "$O/$s.call.tsv"; rm -r "$O/$s.cram" "$O/$s.gaf.gz" "$O/$s.out" "$O/$s.bwa.log"
