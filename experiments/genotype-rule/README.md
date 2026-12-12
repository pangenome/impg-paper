# genotype-rule

Question: which candidate rule should `impg genotype-infer` and `impg genotype cos` (SYNG) use, so that the gain of pangenome/impg#406 on the partition regions stays and the gene regions stop calling copies that lie elsewhere?
User approval: 2026-12-12.

Problem in one sentence: #406 (merge 0e25462) lowered the span minimum from 0.8 to 0.3 and added `--min-anchor-ratio 0.02`, and on the 111 complex-gene regions of experiments/genotype-genes the S288C positive control (pos.S288C.30, truth S288C/S288C) drops from 108 to 61 regions with both haplotypes correct.
Example: GRX3 (S288C#0#chrIV:647145-662145, 15 kb). With #406, impg calls S288C#0#chrXII:587649-592642 and S288C#0#chrXVI:57155-62209. These are two 5 kb copies on other chromosomes, each spanning 0.33 of the region.

Terms:
- candidate: one copy of a panel path that impg scores as a possible allele of the region.
- anchor: a syncmer shared by the region and the candidate.
- span fraction: the stretch of the region between the first and last anchor of a candidate, divided by the stretch covered by the region's unique syncmers.
- anchor ratio: the anchors of a candidate divided by the most anchors of any candidate of the region.
- score A: genotype_score.py, the bp fraction of regions where both called haplotypes are within 0.001 identity of the best panel haplotype for each true haplotype.
- QV: the COSIGT-defined QV of experiments/genotype-cosigt (cosigt_qv.py).
- old rule: span 0.8, no anchor ratio. #406 rule: span 0.3, anchor ratio 0.02.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-rule/` (scripts copied to `scripts/`), cores 236-255.
Read only: `ci-tmp/genotype-genes` (gene regions, k=63 inputs, COSIGT calls and truth graphs) and `ci-tmp/genotype-check` (scorers, partition regions, COSIGT calls on them).

## Protocol

- Tuned set: the 111 complex-gene regions.
- Holdouts: the 1,053 all-gene regions and the 284 partition regions (273 that COSIGT can type), with every rule frozen before they run.
- Each holdout runs once. A loss there is reported as it is, with no re-tuning.
- No change to truths, region sets, samples or scorers.
- Every rule needs a reason that holds without our data, and we write that reason below before scoring.
- A rule with a number takes the number from a principle, or we show its full curve on the tuned set and choose before the holdouts.
- Caveat: the #406 values (span 0.3, ratio 0.02) were chosen in experiments/genotype-candidates on the partition regions. The partition holdout is therefore not clean for any rule that keeps them.

## Step 1: why regions turn wrong (pos.S288C.30, complex set)

impg main e1aad21 gives the same calls as 0e25462 (genotype-genes) in every sample we checked (md5 of the calls files, old and #406 settings).

| rule | both_correct regions, pos.S288C.30 |
|---|---|
| old | 108 of 111 |
| #406 | 61 of 111 |
| COSIGT | 55 of 95 scored |

47 regions turn from both_correct to 34 one_correct and 13 none_correct, with 60 wrong phases (`tables/cause.complex.pos.S288C.30.tsv`, `cause.py`).

| wrong candidate | phases |
|---|---|
| S288C#0 copy at another place, another chromosome | 52 |
| S288C#0 copy at another place, same chromosome (5 to 50 kb away) | 4 |
| another haplotype's copy on another chromosome (ABA#0 x2, AIS#2 x2) | 4 |
| a candidate overlapping the region | 0 |

- 57 of the 60 phases overlap no FastGA homolog interval of the region. The other 3 are repeat copies on other chromosomes that FastGA also aligns to the region.
- Span fraction of the wrong copies is 0.300 to 0.694 (49 of 60 below 0.5), so every one enters only because the span minimum went from 0.8 to 0.3.
- Anchor ratio of the wrong copies is 0.044 to 0.512, so the 0.02 filter removes none of them.

## Candidate rules and their reasons (written before scoring)

1. `path_unique`: a syncmer that lies at two places of one haplotype cannot say which place is the allele, so it does not place a candidate.
   - impg already drops syncmers repeated inside the region (`unique_anchor_hits`). This extends the same reason to the panel side.
   - A copy elsewhere that shares with the region only repeated sequence (a transposon, a gene-family copy) loses all its anchors. The true allele keeps the anchors of its single-copy sequence.
   - No number. Span and ratio stay at the #406 values. We show the full span curve and ratio curve on the tuned set under this rule.
2. `ref_axis`: the region's own haplotype (S288C#0) carries its allele at the region itself, so a copy of that haplotype elsewhere is not an allele.
   - No number. It covers only the reference haplotype, 56 of the 60 wrong phases.
3. `flank1kb`: COSIGT's definition of an allele, which spans both 1 kb flanks of the region (COSIGT rules/impg.smk). Here this means a candidate needs anchors within 1,000 bp of both ends of the region's unique-syncmer extent.
   - The number 1,000 is COSIGT's.
4. `uncovered`: at most N bp of the region lies outside the candidate's anchors, so the minimum span depends on region length.
   - There is no principle for N, so we show the full curve on the tuned set.
5. `old`: revert to span 0.8 and no ratio (baseline).

Before the holdouts we choose by score A and QV on all 9 samples of the tuned set. We weigh pos.S288C.30 and the two AIS samples most, because their truth lies in the panel.
