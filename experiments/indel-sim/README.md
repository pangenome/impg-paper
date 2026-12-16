# Indels of impg graphs against a simulated truth

Problem: we called impg's "gap pairs" (an insertion plus a deletion within 10 bp, absent from minimap2) false indels only by comparison with minimap2 -x asm20, which is itself an alignment and not a truth.

Example: on S. cerevisiae chrV (yeast12nd), with POA scores 5,4,6,2,24,1 we counted 3,380 gap pairs among impg-only indels, and 2,579 of them gave the same haplotype sequence as minimap2 (experiments/indel-concordance/README.md), so we read them as clusters of mismatches written as an insertion plus a deletion.
Here we simulate haplotypes with known SNVs and indels, so every call can be checked against the variants we put in.

## Design (written on 2026-12-16 before any run)

Simulation (sim.py, seed 20261216): the reference is S288C#0#chrV (583,092 bp) from octopus02:/scratch/guarracino/tmp/impg-paper/indels/in/chrV.fa.gz.
We simulate 11 haplotypes on a tree, all in reference coordinates, plus the reference itself (12 sequences in the graph).
- cer1-cer6 (S. cerevisiae-like): a shared branch of 0.003 events per bp plus 0.002 private, 0.5% from S288C.
- mid1-mid2: a shared branch of 0.025 plus 0.005 private, 3% from S288C.
- par1-par3 (S. paradoxus-like, as CBS432 and YPS138, where gap pairs concentrated): a shared branch of 0.105 plus 0.005 private, 11% from S288C.

On every branch 10% of the events are indels and 90% SNVs, and 30% of the SNVs sit in clusters of 2-4 SNVs 2-4 bp apart (span at most 10 bp), the pattern that impg wrote as insertion plus deletion.
Indel sizes run from 1 to 50 bp with P(k) proportional to k^-1.8 (0.547 of indels are 1 bp, 0.855 are 1-5 bp), insertion or deletion with probability 1/2, inserted bases uniform random.
SNV alternative bases are uniform among the 3 others.
Events never overlap and keep one free reference base on both sides, so each truth record stands alone, and an S. paradoxus-like haplotype carries no rearrangement, no repeat expansion and no structural variant above 50 bp.
sim.py writes the truth VCF of each haplotype from the events it applied, and we normalize it with bcftools norm -f -m -any like the calls.

Graph: impg main 5d53894 (/moosefs/guarracino/tools/impg-main-5d53894/impg) aligns all sequences once with FastGA (impg align --format paf, as experiments/poa-scores/prep.sh), then impg graph -a PAF --gfa-engine pggb --deterministic with --poa-scoring 5,4,6,2,24,1 (impg's default), 2,4,6,2,24,1 and 2,4,6,2,26,1, as experiments/poa-scores/run.sh.

VCF: povu b9ac5d6 through the gfa2vcf driver of experiments/poa-scores/vcf-povu.sh, then as experiments/indel-concordance/01-normalize.sh: LV=0 records, vcfwave (vcflib b6f022c) -p 0,19,39,3,39,3, bcftools norm -f -m -any, one haploid VCF per haplotype (hapvcf.py).
minimap2 -cx asm20 calls of each haplotype as experiments/indel-concordance/02-truth.sh (cs2vcf.py keeps positions covered by exactly one alignment).

Scores (run.sh, score.py), for each POA setting, minimap2, and the truth itself (a control that must score 1.0 and 0 edit distance):
- SNV and indel precision and recall from rtg vcfeval per haplotype (baseline = truth, --squash-ploidy --ref-overlap, whole chromosome, no BED), pooled per group (cer, mid, par). A vcfeval TP means the call reproduces the true haplotype sequence there, whatever its representation.
- Haplotype rebuilt from the calls (bcftools consensus on the reference) against the simulated haplotype: edit distance = NM of the minimap2 -x asm20 alignments plus the bp of either sequence outside them.
- Gap pairs, defined as in experiments/indel-concordance/classify.py with the simulation in place of minimap2: a called indel with no true indel of the same kind and size within 10 bp in that haplotype, and a called indel of the opposite kind within 10 bp. Split into (a) vcfeval TP, the same haplotype sequence as the truth in another representation, and (b) vcfeval FP, a wrong sequence. We also count gap pairs where the truth has 2 or more SNVs and no indel within 10 bp.

## Decision rules (written on 2026-12-16 before any run)

1. Are gap pairs false indels? Yes if, for 5,4,6,2,24,1 pooled over all haplotypes, at least 90% of gap pairs have no true indel within 10 bp. Then the split (a) vs (b) says whether they cost sequence accuracy or only representation.
2. POA setting: we confirm the poa-scores choice (2,4,6,2,26,1 on chrV with impg 5d53894) if it has fewer gap pairs than 5,4,6,2,24,1 and indel precision, indel recall and SNV recall at least those of 5,4,6,2,24,1 in each group (cer, mid, par). If both 2,4,6,2,x settings pass, the one with fewer gap pairs pooled wins.
3. minimap2 asm20 as a reference: adequate if its SNV and indel precision and recall are each at least 0.98 in each group. Otherwise we report in which group and type it falls short, and the earlier comparisons against it carry that error.

## Results
