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
Run: run.sh at impg-paper a5934c9 on octopus02 (2026-12-16 15:17-15:20 CET, exit 0), outputs in octopus02:/scratch/guarracino/tmp/impg-paper/indel-sim.
Files: results/sim.tsv (simulated events per haplotype), results/graphs.tsv, results/scores.tsv (score.py, per tool, group and type), results/consensus.tsv (edit distance per haplotype).
Aligner: FastGA through impg align (357 PAF records), the same PAF for the three graphs.
Change from the design: the vcfeval baseline and the consensus control use the truth records as simulated, not left-aligned, because bcftools norm made some records overlap (bcftools consensus skipped 10 of them in par1, edit distance 29 instead of 0). The left-aligned truth serves only the 10-bp neighbourhood checks of score.py.
Controls: the truth scored against itself gives precision and recall 1.0000 and edit distance 0 in every haplotype. 3 of 24,494 truth indels move more than 10 bp when left-aligned, so the 10-bp window misses them.

Truth per haplotype (results/sim.tsv): cer 2,623 SNVs and 292 indels, mid 15,742 SNVs and 1,750 indels, par 57,726 SNVs and 6,414 indels.

### Precision and recall against the simulated truth (vcfeval, pooled per group)

| tool | group | SNV precision | SNV recall | indel precision | indel recall | indel FP | indel FN |
|---|---|---|---|---|---|---|---|
| impg 5,4,6,2,24,1 | cer | 0.9997 | 0.9987 | 0.9775 | 0.9966 | 52 | 6 |
| impg 5,4,6,2,24,1 | mid | 0.9994 | 0.9986 | 0.9785 | 0.9971 | 105 | 10 |
| impg 5,4,6,2,24,1 | par | 0.9992 | 0.9989 | 0.9928 | 0.9970 | 187 | 57 |
| impg 2,4,6,2,24,1 | cer | 1.0000 | 0.9999 | 0.9934 | 0.9966 | 12 | 6 |
| impg 2,4,6,2,24,1 | mid | 0.9997 | 1.0000 | 0.9955 | 0.9980 | 16 | 7 |
| impg 2,4,6,2,24,1 | par | 0.9998 | 1.0000 | 0.9985 | 0.9984 | 30 | 30 |
| impg 2,4,6,2,26,1 | cer | 0.9999 | 1.0000 | 0.9929 | 0.9960 | 13 | 7 |
| impg 2,4,6,2,26,1 | mid | 0.9996 | 1.0000 | 0.9963 | 0.9977 | 13 | 8 |
| impg 2,4,6,2,26,1 | par | 0.9999 | 1.0000 | 0.9981 | 0.9986 | 37 | 27 |
| minimap2 asm20 | cer | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0 | 0 |
| minimap2 asm20 | mid | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0 | 0 |
| minimap2 asm20 | par | 1.0000 | 0.9904 | 1.0000 | 0.9886 | 0 | 219 |

vcfeval scores sequences, so a gap pair that spells the true haplotype counts as TP: precision stays high even when the indel records are wrong as written.
minimap2 misses in par come from the reference positions that cs2vcf.py drops (covered by no alignment or by two): par1 keeps 576,447 of 583,092 bp.

### Indel records as written, and gap pairs

An indel record "not in the truth" has no true indel of the same kind and size within 10 bp in its haplotype.

| tool | group | indel records | not in the truth | gap pairs | (a) same sequence | (b) wrong sequence | truth has 2+ SNVs, no indel, within 10 bp | truth has an indel within 10 bp |
|---|---|---|---|---|---|---|---|---|
| impg 5,4,6,2,24,1 | cer | 2,324 | 608 (0.2616) | 554 | 514 | 40 | 392 | 31 |
| impg 5,4,6,2,24,1 | mid | 4,932 | 1,481 (0.3003) | 1,399 | 1,305 | 94 | 1,109 | 34 |
| impg 5,4,6,2,24,1 | par | 26,397 | 7,808 (0.2958) | 6,540 | 6,382 | 158 | 5,546 | 900 |
| impg 2,4,6,2,24,1 | cer | 1,820 | 105 (0.0577) | 54 | 54 | 0 | 24 | 28 |
| impg 2,4,6,2,24,1 | mid | 3,570 | 118 (0.0331) | 63 | 51 | 12 | 51 | 6 |
| impg 2,4,6,2,24,1 | par | 19,563 | 895 (0.0457) | 358 | 352 | 6 | 243 | 113 |
| impg 2,4,6,2,26,1 | cer | 1,832 | 111 (0.0606) | 70 | 70 | 0 | 42 | 26 |
| impg 2,4,6,2,26,1 | mid | 3,582 | 123 (0.0343) | 68 | 60 | 8 | 47 | 13 |
| impg 2,4,6,2,26,1 | par | 19,562 | 911 (0.0466) | 371 | 355 | 16 | 238 | 125 |
| minimap2 asm20 | cer | 1,752 | 6 (0.0034) | 0 | 0 | 0 | 0 | 0 |
| minimap2 asm20 | mid | 3,484 | 12 (0.0034) | 0 | 0 | 0 | 0 | 0 |
| minimap2 asm20 | par | 18,740 | 315 (0.0168) | 31 | 31 | 0 | 6 | 25 |

The truth holds 1,752 (cer), 3,500 (mid) and 19,242 (par) indel records.
With 5,4,6,2,24,1 impg writes 33,653 indel records for 24,494 true ones, and 9,897 of its records are not in the truth. With 2,4,6,2,24,1 impg writes 24,953, and 1,118 are not in the truth.

### Haplotypes rebuilt from the calls (results/consensus.tsv, edit distance summed over the haplotypes of a group)

| tool | cer (6 haplotypes) | mid (2) | par (3) |
|---|---|---|---|
| impg 5,4,6,2,24,1 | 97 | 200 | 622 |
| impg 2,4,6,2,24,1 | 13 | 40 | 230 |
| impg 2,4,6,2,26,1 | 19 | 39 | 262 |
| minimap2 asm20 | 0 | 0 | 2,459 |

bcftools consensus skipped overlapping impg records (overlap_warnings: 32, 72, 155 for 5,4,6,2,24,1 in cer, mid, par), which adds to the impg distances. minimap2's 2,459 bp in par are the positions cs2vcf.py leaves out.

### Rules

1. Not met as written: with 5,4,6,2,24,1, 7,528 of 8,493 gap pairs (0.8864, threshold 0.90) have no true indel within 10 bp (cer 523 of 554, mid 1,365 of 1,399, par 5,640 of 6,540). By construction none of the 8,493 is a true indel of that kind and size, and 7,047 sit where the truth has only a cluster of 2 or more SNVs. 8,201 of 8,493 (0.9656) spell the true haplotype sequence (a, representation only) and 292 spell a wrong one (b). So the simulation confirms what we inferred from minimap2: the gap pairs are indel records that do not exist, written mostly in place of SNV clusters, and they cost little sequence accuracy.
2. 2,4,6,2,24,1 meets the rule in every group (cer indel recall 0.9966 vs 0.9966, all other values higher, gap pairs 475 vs 8,493 pooled). 2,4,6,2,26,1 fails on cer indel recall, 0.9960 vs 0.9966 (7 vs 6 FN of 1,752). The rule picks 2,4,6,2,24,1 here, while the chrV rebuild with impg 5d53894 (experiments/poa-scores) picked 2,4,6,2,26,1 by 1 gap pair (58 vs 59).
3. minimap2 asm20 is adequate: precision 1.0000 for SNVs and indels in every group, recall 1.0000 in cer and mid, 0.9904 (SNVs) and 0.9886 (indels) in par, all at least 0.98. It writes 31 gap pairs (par), all with the true sequence.

Limits: the simulation has no structural variants, repeat expansions or rearrangements, inserted bases are random (not tandem duplications), and the events keep one free base between them, so it tests the representation of SNVs and small indels, not alignment of difficult regions.
