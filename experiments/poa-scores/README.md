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

## Missing calls: one counter

The earlier "8,451 missing calls" for CR85 was PGGB's count, not impg's: experiments/indel-concordance/results/pggb.hapcounts.tsv line 9 (CR85#0 alt 35,346, ref 28,244, missing 8,451). impg's count with today's scores was already 46,237 (experiments/indel-concordance/results/impg.hapcounts.tsv), and our rerun of 5,4,6,2,24,1 gives the same 46,237. Both come from the same counter, experiments/indel-concordance/hapvcf.py line 34, which adds 1 for every VCF record where the haplotype has no allele ('.'). That count grows with the number of records (79,510 impg records today vs 52,987 with 1,4,6,2,26,1), so settings with more records show more missing calls. table.py now also writes missing_frac_divergent, the missing records of CR85, IFO1802 and ZP591 divided by all their records: today 0.4941, 1,4,6,2,26,1 0.5945, the intermediate settings 0.5235-0.5529.

## Results

- results/chrV.povu-bf2630b.tsv: 8 settings, impg 14b4840 gfa2vcf (povu bf2630b), default vcfwave, scripts b591f33. Times from run.sh (8 threads, 4 runs at once).
- results/chrV.povu-b9ac5d6-wave.tsv: the same 8 graphs, VCF from povu b9ac5d6 (vcf-povu.sh, the calls of impg 205a0b6 gfa2vcf), vcfwave -p 0,19,39,3,39,3 (VCFWAVE_OPTS), scripts f0daaf3. Rule thresholds = today's row in the same table.
- results/chrV.timing.tsv: timing.sh, one graph at a time, 24 threads, octopus04.
- results/chrIV.*: holdout.

## Choice (povu b9ac5d6, vcfwave -p 0,19,39,3,39,3)

Thresholds from today's row of results/chrV.povu-b9ac5d6-wave.tsv: indel precision 0.9508, indel recall 0.9483, SNV recall 0.9789. Four settings meet all three: 2,4,6,2,24,1 (66 gap pairs), 2,4,6,2,26,1 (67), 5,4,8,2,24,1 (101), 4,4,6,2,24,1 (139). The rule picks 2,4,6,2,24,1: 66 gap pairs vs 352 today, indel P/R 0.9779/0.9701 vs 0.9508/0.9483, SNV P/R 0.9981/0.9916 vs 0.9950/0.9789, graph 1,326,055 vs 1,226,712 bp, smoothing 42.1 vs 52.0 s (results/chrV.timing.tsv). Under the old povu and default vcfwave (results/chrV.povu-bf2630b.tsv) no setting met the rule. The chrIV holdout runs on octopus02 with impg 14b4840 plus the seqwish fix (pangenome/seqwish#154): both graphs finished, and on 2026-12-13 both vcfwave runs were still on the 221,834 bp, 9-ALT record at chrIV position 810,525 (since 08:09 MST). holdout.sh writes octopus02:/scratch/guarracino/tmp/impg-paper/indels/poa-scores/chrIV.povu-b9ac5d6-wave.tsv when done. rebuild.sh recomputes the 8 chrV rows with impg 5d53894 (gfasort unchop fix, impg#439) into octopus02:/scratch/guarracino/tmp/impg-paper/indels/poa-scores-5d53894/chrV.impg-5d53894.tsv.

## chrV with impg 5d53894 (gfasort unchop fix)
results/chrV.impg-5d53894.tsv: the same 8 settings, inputs, povu b9ac5d6 and vcfwave -p 0,19,39,3,39,3 as results/chrV.povu-b9ac5d6-wave.tsv, only impg changes (5d53894, impg#439), built by rebuild.sh on octopus02 (2026-12-13, exit 0). Thresholds from this table's 5,4,6,2,24,1 row: indel precision 0.9515, indel recall 0.9626, SNV recall 0.9824. Two settings meet all three: 2,4,6,2,26,1 (58 gap pairs, indel P/R 0.9813/0.9702, SNV R 0.9916) and 2,4,6,2,24,1 (59 gap pairs, 0.9805/0.9721, SNV R 0.9904). The rule picks 2,4,6,2,26,1 by 1 gap pair. With impg 2f053bd the two were 67 and 66 gap pairs and the rule picked 2,4,6,2,24,1.

## chrIV holdout
results/chrIV.povu-b9ac5d6-wave.tsv: chrIV, impg 14b4840 plus the seqwish fix (pangenome/seqwish#154), before the gfasort unchop fix, povu b9ac5d6, vcfwave -p 0,19,39,3,39,3, 8 threads. The 5,4,6,2,24,1 row was finished by resume-chrIV.sh (2026-12-16) from its complete impg.wave.vcf after the first run failed on a full disk. 2,4,6,2,24,1 meets the rule against 5,4,6,2,24,1: 159 vs 1,125 gap pairs, indel P/R 0.9822/0.9655 vs 0.9192/0.9606, SNV P/R 0.9983/0.9826 vs 0.9939/0.9736. 2,4,6,2,26,1 was not run on chrIV.
