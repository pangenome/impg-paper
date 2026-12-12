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

## Scripts

| Script | What it does |
|---|---|
| `config.sh` | Paths (reads genotype-genes/config.sh), cores |
| `01-build.sh NAME COMMIT [PATCH]` | Builds impg at a commit, optionally with a patch from `patches/` |
| `02-infer-genes.sh NAME SET BIN [OPTIONS]` | genotype-infer on a gene set, all 9 samples, as genotype-genes/05-impg.sh |
| `03-candidates.sh SET BIN` | Every candidate copy before the span and ratio filters (genotype cos --emit-report) |
| `05-homologs.sh SET BIN` | FastGA homolog intervals of each region (impg query -d 200000), for labels only |
| `cause.py` | The step 1 table: every wrong phase, its copy, span, ratio, chromosome, axis |
| `04-score-genes.sh SET TAG TOOL=PATTERN...` | Score A and QV on a gene set, as genotype-genes/06-score.sh |
| `06-attempt.sh`, `07-lane.sh`, `lanes/*.tsv` | One attempt (the experimental build with `IMPG_EXP_*` variables) and the lists of attempts |
| `08-part.sh NAME BIN [OPTIONS]` | One setting on the 284 partition regions, as genotype-cosigt/12-four-way.sh, score A and QV |
| `summary.py` | The tables below |
| `patches/exp-rules.patch` | Experimental build: the 4 rules behind `IMPG_EXP_*` variables (not for merge) |
| `patches/fix-path-unique.patch` | The PR change |

## Tuned set: 111 complex genes (2026-12-12 MST)

Each cell gives both_correct regions (score A), the regions scored in brackets, and the bp fraction of QV regions with QVfrac >= 0.8.
The scored count differs between attempts: genotype_score.py scores only regions with a call, so a no-call lowers the bracket. We therefore compare both_correct counts, not bp fractions.
Table: `tables/complex.attempts.tsv`. The experimental build without a rule (`ctl406`) gives the same calls as main e1aad21 in all 9 samples.

| attempt | what changed | sim.2 | sim.5 | sim.10 | sim.30 | sra.AIS | pos.AIS.10 | pos.AIS.30 | pos.S288C.10 | pos.S288C.30 | kept or dropped |
|---|---|---|---|---|---|---|---|---|---|---|---|
| old | span 0.8, ratio 0 (main e1aad21) | 34 (93), 0.5694 | 35 (95), 0.5542 | 35 (95), 0.5429 | 36 (95), 0.5877 | 49 (84), 0.8011 | 58 (70), 0.9582 | 59 (72), 0.9582 | 108 (111), 0.9790 | 108 (111), 0.9790 | baseline |
| r406 | span 0.3, ratio 0.02 (main e1aad21) | 27 (104), 0.3968 | 30 (104), 0.4346 | 26 (104), 0.4261 | 28 (104), 0.4602 | 44 (88), 0.6118 | 48 (88), 0.6880 | 49 (88), 0.6711 | 58 (111), 0.4909 | 61 (111), 0.4909 | baseline |
| cosigt | COSIGT (genotype-genes) | 38 (91), 0.6363 | 37 (91), 0.6149 | 37 (91), 0.6386 | 38 (91), 0.6291 | 47 (80), 0.7126 | 52 (80), 0.7936 | 51 (80), 0.7823 | 55 (95), 0.4974 | 55 (95), 0.4974 | baseline |
| ctl406 | experimental build, no rule: #406 defaults | 27 (104), 0.3968 | 30 (104), 0.4346 | 26 (104), 0.4261 | 28 (104), 0.4602 | 44 (88), 0.6118 | 48 (88), 0.6880 | 49 (88), 0.6711 | 58 (111), 0.4909 | 61 (111), 0.4909 | control: identical calls to #406 |
| pu | path_unique, span 0.3, ratio 0.02 | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 66 (88), 0.8484 | 75 (87), 0.9606 | 76 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | kept (frozen rule) |
| ra | ref_axis, span 0.3, ratio 0.02 | 33 (104), 0.4603 | 34 (104), 0.4811 | 30 (104), 0.4563 | 32 (104), 0.5061 | 48 (88), 0.6231 | 51 (88), 0.6880 | 49 (88), 0.6711 | 110 (111), 0.9885 | 111 (111), 1.0000 | dropped: fixes S288C only, AIS and BBF stay near #406 |
| pu_ra | path_unique, span 0.3, ratio a | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 66 (88), 0.8484 | 75 (87), 0.9606 | 76 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| fl1k | flank 1 kb, span 0.3, ratio 0.02 | 35 (92), 0.5626 | 37 (94), 0.5628 | 36 (94), 0.5513 | 37 (94), 0.5967 | 47 (84), 0.7555 | 56 (68), 0.9569 | 57 (70), 0.9569 | 109 (111), 0.9790 | 109 (111), 0.9790 | dropped: at most +1 over old, AIS below pu |
| unc1000 | at most 1000 bp uncovered, span 0, ratio 0.02 | 35 (92), 0.5626 | 37 (94), 0.5628 | 36 (94), 0.5513 | 37 (94), 0.5967 | 47 (84), 0.7555 | 56 (68), 0.9569 | 57 (70), 0.9569 | 111 (111), 0.9790 | 111 (111), 0.9790 | dropped: curve, no principle for N |
| unc2000 | at most 2000 bp uncovered, span 0, ratio 0.02 | 35 (95), 0.5584 | 37 (97), 0.5587 | 36 (97), 0.5475 | 37 (97), 0.5918 | 47 (84), 0.7669 | 58 (72), 0.9580 | 59 (74), 0.9580 | 108 (111), 0.9790 | 108 (111), 0.9790 | dropped: curve, no principle for N |
| unc5000 | at most 5000 bp uncovered, span 0, ratio 0.02 | 35 (104), 0.5450 | 37 (104), 0.5658 | 35 (104), 0.5553 | 36 (104), 0.5876 | 63 (88), 0.8371 | 71 (88), 0.9493 | 70 (88), 0.9493 | 99 (111), 0.9253 | 98 (111), 0.9253 | dropped: curve, no principle for N |
| unc10000 | at most 10000 bp uncovered, span 0, ratio 0.02 | 23 (104), 0.3830 | 26 (104), 0.4134 | 22 (104), 0.3933 | 24 (104), 0.4020 | 39 (88), 0.6083 | 44 (88), 0.6958 | 46 (88), 0.7183 | 48 (111), 0.4957 | 49 (111), 0.4957 | dropped: curve, no principle for N |
| unc20000 | at most 20000 bp uncovered, span 0, ratio 0.02 | 12 (104), 0.2398 | 15 (104), 0.2425 | 13 (104), 0.2425 | 15 (104), 0.2493 | 27 (88), 0.3801 | 27 (88), 0.4077 | 32 (88), 0.4303 | 28 (111), 0.2553 | 28 (111), 0.2553 | dropped: curve, no principle for N |
| pu_s0 | path_unique, span 0, ratio 0.02 | 37 (104), 0.5071 | 39 (104), 0.5516 | 37 (104), 0.5316 | 40 (104), 0.5781 | 62 (88), 0.7990 | 71 (88), 0.9111 | 74 (88), 0.9111 | 111 (111), 1.0000 | 111 (111), 1.0000 | curve point |
| pu_s0.1 | path_unique, span 0.1, ratio 0.02 | 36 (104), 0.5071 | 39 (104), 0.5516 | 38 (104), 0.5316 | 42 (104), 0.5781 | 64 (88), 0.8371 | 74 (87), 0.9493 | 75 (87), 0.9493 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| pu_s0.2 | path_unique, span 0.2, ratio 0.02 | 37 (104), 0.5213 | 39 (104), 0.5658 | 38 (104), 0.5411 | 40 (104), 0.5639 | 66 (88), 0.8484 | 76 (87), 0.9606 | 77 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| pu_s0.4 | path_unique, span 0.4, ratio 0.02 | 40 (104), 0.5645 | 40 (104), 0.5712 | 38 (104), 0.5510 | 39 (104), 0.5932 | 63 (88), 0.8484 | 72 (87), 0.9606 | 75 (87), 0.9606 | 109 (109), 1.0000 | 109 (109), 1.0000 | curve point |
| pu_s0.5 | path_unique, span 0.5, ratio 0.02 | 38 (103), 0.5645 | 38 (103), 0.5712 | 36 (103), 0.5510 | 36 (103), 0.5932 | 60 (88), 0.8371 | 70 (85), 0.9601 | 72 (85), 0.9601 | 108 (108), 1.0000 | 108 (108), 1.0000 | curve point |
| pu_s0.6 | path_unique, span 0.6, ratio 0.02 | 38 (98), 0.5699 | 37 (99), 0.5617 | 37 (101), 0.5415 | 37 (101), 0.5837 | 56 (83), 0.8259 | 65 (77), 0.9597 | 67 (78), 0.9597 | 107 (107), 1.0000 | 107 (107), 1.0000 | curve point |
| pu_s0.7 | path_unique, span 0.7, ratio 0.02 | 33 (84), 0.5922 | 32 (86), 0.5763 | 34 (88), 0.5647 | 34 (88), 0.6104 | 47 (74), 0.8081 | 55 (66), 0.9582 | 57 (68), 0.9582 | 98 (98), 1.0000 | 98 (98), 1.0000 | curve point |
| pu_s0.8 | path_unique, span 0.8, ratio 0.02 | 32 (83), 0.5922 | 31 (85), 0.5823 | 31 (86), 0.5706 | 32 (86), 0.6168 | 45 (73), 0.7999 | 53 (62), 0.9569 | 54 (65), 0.9569 | 96 (96), 1.0000 | 96 (96), 1.0000 | curve point |
| pu_s0.9 | path_unique, span 0.9, ratio 0.02 | 33 (83), 0.5922 | 32 (85), 0.5823 | 32 (86), 0.5863 | 34 (86), 0.6325 | 42 (73), 0.7704 | 50 (60), 0.9556 | 51 (63), 0.9556 | 94 (94), 1.0000 | 94 (94), 1.0000 | curve point |
| pu_s1 | path_unique, span 1, ratio 0.02 | 31 (69), 0.6303 | 27 (71), 0.5811 | 28 (72), 0.6096 | 30 (72), 0.6612 | 32 (66), 0.6500 | 36 (42), 0.9214 | 37 (45), 0.9449 | 84 (84), 1.0000 | 84 (84), 1.0000 | curve point |
| pu_r0 | path_unique, span 0.3, ratio 0 | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 66 (88), 0.8484 | 75 (87), 0.9606 | 75 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| pu_r0.005 | path_unique, span 0.3, ratio 0.005 | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 66 (88), 0.8484 | 75 (87), 0.9606 | 75 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| pu_r0.01 | path_unique, span 0.3, ratio 0.01 | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 66 (88), 0.8484 | 75 (87), 0.9606 | 75 (87), 0.9606 | 111 (111), 1.0000 | 110 (111), 1.0000 | curve point |
| pu_r0.05 | path_unique, span 0.3, ratio 0.05 | 37 (104), 0.5263 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 65 (88), 0.8484 | 73 (86), 0.9606 | 75 (86), 0.9606 | 110 (110), 1.0000 | 109 (110), 1.0000 | curve point |
| pu_r0.1 | path_unique, span 0.3, ratio 0.1 | 38 (104), 0.5406 | 39 (104), 0.5712 | 38 (104), 0.5462 | 40 (104), 0.5693 | 61 (88), 0.8484 | 70 (84), 0.9715 | 71 (85), 0.9715 | 109 (110), 0.9923 | 109 (110), 1.0000 | curve point |
| pu_r0.2 | path_unique, span 0.3, ratio 0.2 | 40 (101), 0.5603 | 39 (103), 0.5768 | 37 (103), 0.5515 | 38 (103), 0.5748 | 61 (88), 0.8484 | 69 (82), 0.9715 | 70 (82), 0.9715 | 105 (106), 0.9922 | 105 (106), 1.0000 | curve point |
| pu_r0.5 | path_unique, span 0.3, ratio 0.5 | 37 (98), 0.5892 | 34 (100), 0.5690 | 35 (100), 0.5767 | 36 (100), 0.6270 | 51 (88), 0.7554 | 59 (72), 0.8942 | 60 (74), 0.8942 | 105 (105), 1.0000 | 104 (105), 1.0000 | curve point |

### What the tuned set shows

- `path_unique` (pu) fixes the S288C control: pos.S288C.30 both_correct 110 of 111, against 108 (old), 61 (#406) and 55 of 95 (COSIGT).
  - The one region left, chrV_573092_583092, calls CIH#1#chrV_3:126000-129755. That copy lies inside the FastGA homolog of the region (CIH#1#chrV_3:125989-131691), so the error is on the homolog axis and is a cosine decision, not a copy elsewhere.
- pu raises the AIS samples above every baseline:

  | sample | pu | old | #406 | COSIGT |
  |---|---|---|---|---|
  | sra.AIS | 66 | 49 | 44 | 47 |
  | pos.AIS.30 | 76 | 59 | 49 | 51 |

- On BBF it raises both_correct regions, sim.30 40 against 36 (old), 28 (#406) and 38 (COSIGT).
- On BBF it lowers the QV bp fraction: sim.30 0.5693 against 0.5877 (old) and 0.6291 (COSIGT). sim.2 0.5263 against 0.5694 (old) and 0.6363 (COSIGT).
- `ref_axis` fixes S288C (111 of 111) but leaves the other samples near #406 (sra.AIS 48), and `pu_ra` equals pu in every sample.
- `flank1kb` and `unc1000` stay within 2 regions of the old rule, `unc2000` equals the old rule on S288C, and `unc5000`-`unc20000` fall towards #406 or below.
- Span curve under pu, both_correct regions:

  | span minimum | 0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1 |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | sra.AIS | 62 | 64 | 66 | 66 | 63 | 60 | 56 | 47 | 45 | 42 | 32 |
  | pos.AIS.30 | 74 | 75 | 77 | 76 | 75 | 72 | 67 | 57 | 54 | 51 | 37 |
  | pos.S288C.30 | 111 | 110 | 110 | 110 | 109 | 108 | 107 | 98 | 96 | 94 | 84 |
  | sim.30 | 40 | 42 | 40 | 40 | 39 | 36 | 37 | 34 | 32 | 34 | 30 |

  The curve is flat from 0.1 to 0.4, and 0.3 (the #406 value) lies on it.
- Ratio curve under pu: 0 to 0.02 give the same calls except pos.AIS.30 (75 at 0 and 76 at 0.02). From 0.05 up the AIS counts fall (sra.AIS 65, 61, 61, 51 at 0.05, 0.1, 0.2, 0.5).

### Frozen rule (chosen before the holdouts)

The rule is `path_unique` with span 0.3 and ratio 0.02 left at the #406 values. This is the PR change, `patches/fix-path-unique.patch`, and it gives the same calls as the experimental `pu` in all 9 samples.
- We keep span 0.3 because it lies on the flat part of the span curve.
- We keep ratio 0.02 because the ratio curve is flat up to 0.02.
- Neither number moves, so the diff stays one rule.

Holdouts: the 1,053 all-gene regions and the 284 partition regions (273 COSIGT can type). Each runs once with the old rule, the #406 rule and the frozen rule, side by side with COSIGT.

## Holdouts, run once after the freeze (2026-12-12 MST)

### 284 partition regions, 273 that COSIGT can type (`08-part.sh`, `part_summary.py`, `tables/part.holdout.tsv`)

Each cell gives score A both_correct bp fraction over the 273 regions (both_correct regions in brackets), then the QV bp fraction with QVfrac >= 0.8.
The old and #406 columns of main e1aad21 equal the genotype-cosigt README table in every cell (0.7803 and 0.8102 on sra.AIS), and so does COSIGT.

| sample | COSIGT | old | #406 | path_unique (frozen) |
|---|---|---|---|---|
| sim.2 | 0.4819 (137), 0.9361 | 0.5417 (140), 0.9169 | 0.5478 (142), 0.8939 | 0.5443 (139), 0.8939 |
| sim.5 | 0.5068 (144), 0.9331 | 0.5458 (145), 0.9209 | 0.5208 (142), 0.9255 | 0.5167 (141), 0.9155 |
| sim.10 | 0.5316 (150), 0.9485 | 0.5786 (156), 0.9390 | 0.5779 (155), 0.9299 | 0.5796 (156), 0.9271 |
| sim.30 | 0.5408 (151), 0.9413 | 0.5573 (151), 0.9371 | 0.5579 (152), 0.9205 | 0.5579 (152), 0.9202 |
| sra.AIS | 0.7258 (186), 0.8055 | 0.7803 (194), 0.8396 | 0.8102 (200), 0.8451 | 0.8107 (202), 0.8457 |
| pos.AIS.10 | 0.8069 (219), 0.9728 | 0.8608 (224), 0.9819 | 0.8900 (229), 0.9873 | 0.8904 (231), 0.9880 |
| pos.AIS.30 | 0.8093 (219), 0.9671 | 0.8659 (227), 0.9881 | 0.8958 (233), 0.9935 | 0.8963 (235), 0.9942 |
| pos.S288C.10 | 0.9945 (271), 0.9891 | 0.9956 (271), 0.9941 | 0.9995 (271), 0.9980 | 1.0000 (273), 1.0000 |
| pos.S288C.30 | 0.9951 (272), 0.9898 | 0.9956 (271), 0.9941 | 0.9995 (271), 0.9980 | 1.0000 (273), 1.0000 |

The frozen rule keeps the sra.AIS gain: 0.8107 (202 regions) against 0.8102 (200) with #406 and 0.7803 (194) with the old rule.
Losses against #406:
- sim.2: 0.5443 (139) against 0.5478 (142).
- sim.5: 0.5167 (141) against 0.5208 (142), and against 0.5458 (145) with the old rule. The QV fraction is 0.9155 against 0.9255 (#406) and 0.9209 (old).
- sim.10 QV: 0.9271 against 0.9299.
- sim.30 QV: 0.9202 against 0.9205.

### 1,053 all-gene regions, score A (`tables/all.holdoutA.tsv`)

Each cell gives both_correct regions (regions scored in brackets) and the both_correct bp fraction of the scored regions.
COSIGT and the QV wait for genotype-genes' COSIGT run on this set, which is still running.

| sample | old | #406 | path_unique (frozen) |
|---|---|---|---|
| sim.2 | 570 (1016), 0.5602 | 551 (1024), 0.5297 | 571 (1025), 0.5560 |
| sim.5 | 599 (1017), 0.5874 | 581 (1024), 0.5591 | 601 (1025), 0.5844 |
| sim.10 | 597 (1017), 0.5850 | 579 (1024), 0.5563 | 599 (1025), 0.5815 |
| sim.30 | 613 (1017), 0.6020 | 592 (1024), 0.5689 | 610 (1025), 0.5933 |
| sra.AIS | 731 (954), 0.7655 | 723 (958), 0.7453 | 750 (958), 0.7820 |
| pos.AIS.10 | 831 (938), 0.8837 | 823 (956), 0.8501 | 857 (957), 0.8945 |
| pos.AIS.30 | 839 (939), 0.8910 | 834 (956), 0.8606 | 865 (957), 0.9025 |
| pos.S288C.10 | 1040 (1053), 0.9881 | 982 (1053), 0.9169 | 1049 (1052), 0.9973 |
| pos.S288C.30 | 1041 (1053), 0.9890 | 987 (1053), 0.9224 | 1049 (1052), 0.9973 |

Loss against the old rule: sim.30 has 610 both_correct regions against 613.

PR: pangenome/impg#426 (branch fix/genotype-candidate-rule on main e1aad21, commit 283d7fa), with the same calls as the frozen `pu` on the 111 complex genes in all 9 samples.

### CI on #426 (2026-12-12 ~10:15 MST)

ubuntu-latest and ubuntu-24.04-arm fail one existing test, `test_syng_infer_cnv_repeated_syncmer_path_calls_duplicated_haplotype` (tests/test_syng_integration.rs), and we reproduced the failure on lambda01.
- The panel holds sampleSingle (A-copy-B) and sampleDouble (A-copy-copy-B), and the test types sampleSingle#0#chr1:0-1700 with `--phase-block-size 600`. Block 600-1200 lies entirely inside the 700 bp copy.
- With the rule, every syncmer of that block lies at two places of sampleDouble, so sampleDouble is not a candidate.
- The #399 mask then removes every sampleSingle node, because the panel carries them outside the candidates. The block gets NO_CALL ("sample pack has zero coverage over candidate graph features"), and the mosaic has 2 blocks where the test asserts at least 3.
- Main e1aad21 calls that block with two separate sampleDouble candidates (602-1173 and 1302-1951).

We asked the coordinator to choose between three options:
1. Keep the rule and change the test.
2. A copy-level variant of the rule, which is a new rule after the freeze.
3. Revert the defaults to the old rule.

Decision (coordinator, from the user, 2026-12-12: "do the best thing, do not cheat"): we chose option 1 and left the rule unchanged.
- Block 600-1200 now asserts NO_CALL, with its reason in the test comment.
- Two mosaic assertions used that block's row, so they had to change too. The mosaic now has to hold exactly blocks 0 and 2. Before, sampleDouble had to appear as a mosaic path; now it has to appear as a block-2 candidate in the calls. The read-link reward check moves from row 3 onward to row 2 onward.
- The whole-range assertion (sampleDouble called first) is unchanged.
- The PR body states the behavior change, the ASP3-2 no-call and the holdout losses. Commit 472b40c.

Untested idea, not run: a copy-level rule. A syncmer would be ambiguous only when it lies in two different copies of one haplotype after `spanning_copies` chains the hits, so a tandem duplication would stay one copy and keep its anchors. It would need a fresh holdout.

Merged 2026-12-12 10:42 MST after green CI on ubuntu-latest, ubuntu-24.04-arm and macos-latest at head 472b40c: merge commit e3c79a0 on pangenome/impg main.

### 1,053 all-gene regions, with COSIGT and QV (scored 2026-12-12 11:49 MST, `tables/all.holdout.tsv`)

We scored after genotype-genes ended its scoring ("end score all" at 11:47 MST). The impg mosaics are those of the single run above, and score A of all three impg settings is identical to `tables/all.holdoutA.tsv`. COSIGT's QV equals genotype-genes' own `score/all/B/qv_summary.tsv`.
Each cell gives four numbers:
- both_correct regions
- regions scored (in brackets)
- score A bp fraction
- QV bp fraction with QVfrac >= 0.8 (QV regions in brackets)

| sample | old | #406 | new (path_unique) | COSIGT |
|---|---|---|---|---|
| sim.2 | 570 (1016), 0.5602, 0.9229 (966) | 551 (1024), 0.5297, 0.8838 (972) | 571 (1025), 0.5560, 0.9099 (971) | 614 (1010), 0.6055, 0.9347 (972) |
| sim.5 | 599 (1017), 0.5874, 0.9289 (967) | 581 (1024), 0.5591, 0.8946 (972) | 601 (1025), 0.5844, 0.9198 (971) | 619 (1010), 0.6089, 0.9342 (972) |
| sim.10 | 597 (1017), 0.5850, 0.9324 (967) | 579 (1024), 0.5563, 0.8976 (972) | 599 (1025), 0.5815, 0.9198 (971) | 623 (1010), 0.6146, 0.9352 (972) |
| sim.30 | 613 (1017), 0.6020, 0.9339 (967) | 592 (1024), 0.5689, 0.9050 (972) | 610 (1025), 0.5933, 0.9267 (971) | 631 (1010), 0.6210, 0.9382 (972) |
| sra.AIS | 731 (954), 0.7655, 0.9107 (843) | 723 (958), 0.7453, 0.8813 (845) | 750 (958), 0.7820, 0.9161 (845) | 714 (949), 0.7471, 0.8955 (845) |
| pos.AIS.10 | 831 (938), 0.8837, 0.9620 (838) | 823 (956), 0.8501, 0.9211 (844) | 857 (957), 0.8945, 0.9640 (844) | 820 (949), 0.8581, 0.9452 (845) |
| pos.AIS.30 | 839 (939), 0.8910, 0.9620 (838) | 834 (956), 0.8606, 0.9206 (844) | 865 (957), 0.9025, 0.9640 (844) | 821 (949), 0.8586, 0.9475 (845) |
| pos.S288C.10 | 1040 (1053), 0.9881, 0.9944 (1031) | 982 (1053), 0.9169, 0.9184 (1031) | 1049 (1052), 0.9973, 0.9967 (1031) | 962 (1031), 0.9212, 0.9156 (1031) |
| pos.S288C.30 | 1041 (1053), 0.9890, 0.9953 (1031) | 987 (1053), 0.9224, 0.9208 (1031) | 1049 (1052), 0.9973, 0.9991 (1031) | 959 (1031), 0.9170, 0.9128 (1031) |

- New against old: the AIS and S288C samples gain in both scores. sra.AIS has 750 regions against 731 (QV 0.9161 against 0.9107), and pos.S288C.30 has 1049 against 1041 (QV 0.9991 against 0.9953).
- On BBF the new rule loses QV in all four depths, for example sim.30 0.9267 against 0.9339 and sim.2 0.9099 against 0.9229. Its both_correct count is within 3 regions of the old rule: sim.30 610 against 613.
- COSIGT beats every impg setting on BBF, for example sim.30 631 regions against 610 (new) and 613 (old), QV 0.9382 against 0.9267 (new) and 0.9339 (old).
- On the AIS and S288C samples the new rule beats COSIGT, for example sra.AIS 750 against 714 and pos.S288C.30 1049 against 959.
