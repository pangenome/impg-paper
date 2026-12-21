# paper-placeholders: numbers for the draft placeholders Y3, Y4, Y7, Y8

## Y4: variants by type (Fig. 3d, 3e)
`y4-run.sh` (octopus07) runs `y4-types.py` on the Fig. 3 VCFs of impg 69a9964 (experiments/fig3-impg-main, commits a023a1f, e7af3b9): the chrV strict VCFs after `vcfbub -l 0 -a 10000` and vcfwave (impg and PGGB), and the 5 impg region VCFs of Fig. 3e (raw gfa2vcf).
Counts are unique (POS, REF, ALT) alleles. Types as indel-concordance/compare.py, with its `other` split into mnp (same length > 1) and complex; `_gt50` = length change > 50 bp.
The chrV rows equal results/strict-vcfbub/strict.tsv (strict all, snv, indel, indel_>50, other = mnp + complex), and the region rows equal results/regions.vcf.tsv (snv; indel + other).
Table: tables/y4.types.tsv, log tables/y4-run.log.
