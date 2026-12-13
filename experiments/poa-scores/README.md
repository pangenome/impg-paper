# POA scores for impg smoothing

Problem: impg smooths partition graphs with spoa in local mode with POA scores 5,4,6,2,24,1 (match, mismatch, gap open, gap extend, second gap open, second gap extend; impg 14b4840 src/graph.rs:436), and with match 5 one 1-bp deletion plus one 1-bp insertion (3 matches minus 2 gaps of 6 = 3) beats two mismatches (2 matches minus 2 mismatches of 4 = 2), so smoothing writes false insertion+deletion pairs ("gap pairs").

Example, on S. cerevisiae chrV (yeast12nd, 12 haplotypes): with 5,4,6,2,24,1 we count 3,380 gap pairs among impg-only indels, with PGGB's 1,4,6,2,26,1 we count 264, but recall against minimap2 drops (indel 0.6705 to 0.4323, SNV 0.7490 to 0.6043).

## Decision rule (written on 2026-12-12 before any run of this experiment)

We choose the setting with the fewest gap pairs among impg-only indels (class "not in minimap2: gap pair in this tool" of experiments/indel-concordance/04-classify.sh) among the settings that meet all three conditions against the minimap2 asm20 truth (strict-compare.sh, level ti):
- indel recall >= 0.6705 (today's)
- SNV recall >= 0.7490 (today's)
- indel precision >= 0.7970 (today's)

If no setting meets all three, we keep today's 5,4,6,2,24,1 and report the trade-off.

## Candidates on chrV

The pair beats two mismatches when 3m - 2o > 2m - 2x, that is m > 2o - 2x (m match, x mismatch, o gap open, with a 1-bp gap costing o in spoa).

| setting | why |
|---|---|
| 5,4,6,2,24,1 | today's default, rebuilt with the same binary as a control |
| 1,4,6,2,26,1 | PGGB/smoothxg |
| 2,4,6,2,26,1 | match 2, PGGB gaps |
| 2,4,6,2,24,1 | match 2, today's gaps |
| 3,4,6,2,26,1 | match 3, PGGB gaps |
| 3,4,6,2,24,1 | match 3, today's gaps |
| 4,4,6,2,24,1 | match 4: pair and two mismatches tie (m = 2o - 2x) |
| 5,4,8,2,24,1 | keep match 5, gap open 8 (2o - 2x = 8 > 5), one factor from today |

spoa global mode: impg 14b4840 smoothing builds its spoa engine with SpoaAlignmentType::kSW (local) in build_spoa_engine (src/graph.rs:429-433, called from src/smooth.rs:2129, 2220, 2294) with no option to change it, so we do not test global mode here.

## Fixed inputs

impg 14b4840 binary (povu bf2630b) on octopus02 at /scratch/guarracino/tmp/impg-paper/indels/bin/impg14, the FastGA PAF /scratch/guarracino/tmp/impg-paper/indels/gap/aln/alignments.paf, the PGGB 0.7.2 -p 75 chrV graph and VCF in /scratch/guarracino/tmp/impg-paper/indels/in, and a frozen copy of experiments/indel-concordance (strict-compare.sh, 04-classify.sh and helpers) at the commit recorded in each run log. Only --poa-scoring changes.

## Holdout

After choosing on chrV, we run the chosen setting and today's on chrIV (1.40-1.57 Mb per haplotype, no rDNA array, unlike chrXII), with its own FastGA PAF (impg align) and its own PGGB -p 75 graph, and report both.

## Status (2026-12-12 20:42 MST)

results/chrV.partial.tsv holds 5 of 8 chrV settings (run.sh with -t 8, 4 runs in parallel, so times include contention; timing.sh gives sequential times). The first batch failed at 01-normalize.sh because the frozen copy lacked experiments/yeast235/vcf_compare.py; we added it from b591f33 and reran 5,4,6,2,24,1, 1,4,6,2,26,1, 2,4,6,2,26,1, 2,4,6,2,24,1 (running). chrIV holdout inputs (prep.sh chrIV: FastGA PAF 14,406 records, PGGB -p 75) are running.
