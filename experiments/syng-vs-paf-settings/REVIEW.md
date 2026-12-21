# Review of syng-vs-paf-settings (commit 0a60bd3)

Reviewer: an agent that did not build the experiment, 2026-12-21, on lambda01 cores 64-127.
Scripts: `experiments/syng-vs-paf-settings/review/`, outputs on `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-vs-paf-settings-review/`, small tables copied to `review/tables/`.
I did not change any file of the experiment.

## Verdict

The problem in one sentence: the paper commands (commit 2a79133, `experiments/yeast235/05-region.sh`) now merge alignment intervals up to 40 kb apart (`-d 40k`) instead of 10 kb, and this review asks whether the evidence holds.
For the spanning call (a haplotype counts as present across the whole region), the evidence holds under every choice I varied: `-d 40k` gains 32 to 80 true spanning pairs per half and adds 1 to 39 false ones, and the F1 at `-d 40k` is never lower than at `-d 10k`.
The insertion evidence is smaller than the pair counts suggest: the 24 tuning pairs with an insertion above 20 kb are 11 independent insertion events at 6 S288C sites, and 18 of the 24 pairs are one site (MAL1, chrVII about 1.06 Mb) counted through 3 overlapping regions in 6 haplotypes.
All the gain on insertions of 5 to 20 kb is already reached at `-d 25k` (262/378 tuning, 276/315 holdout, the same as `-d 40k`).
`-d 40k` has a cost the experiment's tables show but the decision did not weigh: on the holdout half the bp precision of the query intervals falls from 0.9915 (`-d 10k`) to 0.9830 (`-d 40k`), because `-d 40k` joins a gene and a second copy 32 kb away into one interval.
Example: gene YNL017C (339 bp, S288C#0#chrXIV:595662-596001) gives two pieces in ALI#2 at `-d 10k` (chrXIV:564938-565219 and chrXIV:597438-597776) and one 32,838 bp interval at `-d 40k` (chrXIV:564938-597776), and 21 of the 48 query intervals of this gene are longer than 5 kb at `-d 40k` (0 of 69 at `-d 10k`).
05-region.sh uses the same `-d` for `query -o bed`, `-o gfa`, refine and similarity on gene families with copies near each other (CUP1, ENA, ASP3, MAL1), so this copy merging can reach the paper figures.

## Check 1. Methods against a known answer

I built a haplotype SIM#0 from the 16 S288C#0 chromosomes with 0.5% random substitutions and 13 known events on chrV (review/r01-sim.py), aligned S288C#0 onto it with the experiment's minimap2 command, and ran the experiment's own 03-truth.py unchanged (review/r01-sim.sh).
All 13 windows got the expected label, and all 9 windows with a known homolog length got it to the base pair (review/tables/sim.tsv).

| event | expected | truth label | homolog length minus window length |
|---|---|---|---|
| random insertion 8 kb | spans | spans | 8,000 |
| random insertion 30 kb | spans | spans | 30,000 |
| random insertion 150 kb | not spanning (above the 100 kb cap) | not spanning | 150,000 |
| deletion 10 kb | spans | spans | -10,000 |
| inversion 5 kb inside the window | spans (by definition) | spans | 0 |
| translocation of the right half to chrIII | not spanning | not spanning | none |
| tandem duplication 5 kb | spans | spans | 5,000 |
| deletion of the right flank | not spanning | not spanning | none |
| inversion of the whole window | spans (minus strand) | spans | 0 |
| no event (control) | spans | spans | 0 |
| Ty1 insertion (YARCTy1-1, 5,924 bp) | spans | spans | 5,924 |
| insertion of a 30 kb copy of chrXII | spans | spans | 30,000 |
| random insertion 25 kb inside the left flank | spans | spans | 25,000 |

I also recomputed the truth with my own parameterized copy of the rule (review/truthv.py) and it reproduces the experiment's truth.tsv on all 337,977 region-haplotype pairs (label and homolog length, `cmp` identical).
Not checked against a known answer: the truth intervals used for the bp metrics (the lifted records clipped to the window), and events at less than 1% sequence identity.

## Check 2. Analysis choices, and how much each moves the `-d 10k` vs `-d 40k` conclusion

I changed one choice at a time and scored PAF `-d 10k` and `-d 40k` (refine off, the 42 S. cerevisiae haplotypes) against each truth (review/r03-truthv.sh, review/r04-sens.py, review/tables/sens.delta.tsv).
"Gain" is true spanning pairs at `-d 40k` minus `-d 10k`, "added false" is false spanning pairs at `-d 40k` minus `-d 10k`.

| truth choice | spanning pairs (47 haplotypes) | tuning gain / added false | holdout gain / added false | tuning F1 10k, 40k | holdout F1 10k, 40k | insertion > 20 kb recall at 40k, tuning (holdout) |
|---|---|---|---|---|---|---|
| base (asm20, flank 1 kb, coverage 0.9, cap 100 kb, inversions span) | 299,319 | 56 / 7 | 76 / 8 | 0.9861, 0.9863 | 0.9875, 0.9877 | 18/24 (5/7) |
| flank 500 bp | 298,634 | 56 / 7 | 77 / 7 | 0.9857, 0.9859 | 0.9870, 0.9873 | 18/25 (5/7) |
| flank 2 kb | 300,018 | 55 / 8 | 73 / 11 | 0.9856, 0.9858 | 0.9866, 0.9868 | 17/23 (5/6) |
| coverage 0.5 | 307,902 | 57 / 6 | 78 / 6 | 0.9812, 0.9814 | 0.9832, 0.9834 | 18/25 (5/8) |
| coverage 0.8 | 302,190 | 57 / 6 | 77 / 7 | 0.9851, 0.9853 | 0.9862, 0.9865 | 18/24 (5/7) |
| coverage 0.95 | 296,903 | 56 / 7 | 76 / 8 | 0.9862, 0.9864 | 0.9878, 0.9880 | 18/24 (5/7) |
| coverage 1.0 | 210,100 | 32 / 31 | 45 / 39 | 0.8450, 0.8450 | 0.8484, 0.8484 | 8/8 (2/3) |
| cap 20 kb | 299,288 | 38 / 25 | 71 / 13 | 0.9862, 0.9863 | 0.9875, 0.9877 | no such pairs |
| cap 50 kb | 299,319 | 56 / 7 | 76 / 8 | same as base | same as base | 18/24 (5/7) |
| no cap | 299,319 | 56 / 7 | 76 / 8 | same as base | same as base | 18/24 (5/7) |
| inversion inside the homolog turns the pair non-spanning | 299,291 | 55 / 8 | 74 / 10 | 0.9861, 0.9863 | 0.9874, 0.9876 | 17/23 (4/6) |
| minimap2 asm20, secondary records too | 299,452 | 56 / 7 | 77 / 7 | 0.9860, 0.9862 | 0.9873, 0.9875 | 18/24 (5/7) |
| minimap2 asm5 | 277,504 | 55 / 8 | 65 / 19 | 0.9844, 0.9846 | 0.9866, 0.9868 | 17/23 (5/6) |
| wfmash 6f57056 defaults (-p 90 -s 5k) | 293,459 | 43 / 20 | 60 / 24 | 0.9876, 0.9877 | 0.9902, 0.9903 | 6/6 (4/5) |

What each row says:
- The 100 kb cap does nothing on sub48: no truth pair has an insertion between 50 kb and any size (cap 50 kb, 100 kb and none give 299,319 spanning pairs each). With a 20 kb cap the 31 pairs above 20 kb become non-spanning, so `-d 40k` calls on them count as false.
- Counting inversions as spanning changes 28 of 337,977 pairs.
- Flank size and coverage between 0.5 and 0.95 move the gain by at most 5 pairs. Only coverage 1.0 (every flank base aligned) makes the gain equal the added false calls, and F1 ties.
- With asm5 or wfmash as truth the direction holds, with fewer gains and more added false calls (wfmash 43 gained, 20 added false on tuning).

Tuning/holdout split (review/tables/sens.delta.tsv, base truth): with odd/even chromosomes, chrI-VIII vs chrIX-XVI, and two seeded random region halves, `-d 40k` gains 52 to 80 true pairs and adds 1 to 14 false ones on every half, and the F1 at `-d 40k` is the higher one on all 8 halves.

Tie rule (07-select.py: settings within 0.0005 of the best tuning F1 tie, then smallest `-d`): the rule never picks `-d 40k` except at a tie width of 0, and its pick depends on the pool.
With refine on and refine off in the pool (as in 07-select.py) it picks `-d 20k`, with refine off only it picks `-d 10k` on 55 of the 56 truth and split combinations (coverage 1.0 with random split seed 2 picks `-d 5k`, review/tables/sens.pick.tsv).
At tie widths 0, 0.0001, 0.0005 and 0.001 (refine off only, odd/even, base truth) it picks `-d 40k`, `-d 20k`, `-d 10k` and `-d 10k`.
So the F1 score fixed in advance cannot separate `-d 10k` from `-d 40k` (0.9861 vs 0.9863 tuning), and the `-d 40k` decision rests on the insertion table of 10-indel.py, which the experiment wrote after the metrics existed (10-indel.py modified 17:44 CET, metrics 17:42 CET).
File times: 07-select.py was last modified at 17:23 CET, after the PAF scores (17:14 CET) and the first SYNG scores (SYNG gap 30000 `-d 10k` scored at 17:15 CET), so I cannot confirm from the files that the tie rule predates the results. 03-truth.py was last modified at 17:13 CET, after the first impg runs started (16:57 CET), and I cannot see what changed.

Not varied: the haplotype set (cer42 only, the 5 other species excluded), the gene filter (at least 101 bp), the tile quotas and strata, and every choice for the SYNG conclusions.

## Check 3. Numbers recomputed from the raw outputs

I recomputed with awk only, from regions/truth.tsv, runs/*/r0.sup and regions/regions.tsv, without the experiment's code (review/r06-recompute.sh, review/tables/recompute.txt).
All 27 numbers match the README.

| number | README | recomputed |
|---|---|---|
| truth spanning pairs, 47 haplotypes | 299,319 | 299,319 of 337,977 |
| PAF `-d 10k` insertion 5-20 kb, tuning (holdout) | 226/378 (213/315) | 226/378 (213/315) |
| PAF `-d 40k` insertion 5-20 kb, tuning (holdout) | 262/378 (276/315) | 262/378 (276/315) |
| PAF `-d 10k` and `-d 40k` insertion > 20 kb, tuning (holdout) | 0/24 (0/7) and 18/24 (5/7) | 0/24 (0/7) and 18/24 (5/7) |
| PAF `-d 10k` holdout true, false, missed spanning pairs, F1 | 154,647, 645, 3,275, 0.9875 | 154,647, 645, 3,275, 0.9875 |
| PAF `-d 10k` and `-d 40k` tuning F1 | 0.9861 and 0.9863 | 0.9861 and 0.9863 |
| MAL1.core truth spanning, PAF calls at `-d` 1k, 10k, 20k, 25k, 40k | 20, 1, 1, 2, 6, 6 | 20, 1, 1, 2, 6, 6 |
| SYNG gap 30000 `-d 10k` tuning missed, extra, extra in Ty regions, Ty precision | 17,608, 2,272, 1,414, 0.3189 | 17,608, 2,272, 1,414, 0.3189 |

Not checked: the other numbers of the README (the SYNG rows of the bridging table, the selection table bp columns, agreement and Jaccard, the cause split, runtime, eyeball rows).

## Check 4. Circularity

minimap2 is independent of FastGA and SYNG here: the truth comes from minimap2 2.26 `-x asm20` on the raw sequences (01-build.sh), the PAF from FastGA `-H -f2` plus the 1:1 filter, and the SYNG index from `impg syng` on the sequences, and no tool reads another tool's output.
Two shared dependencies remain, and neither is circular:
- The truth copies impg refine's definition (1 kb flanks, `--span-bp`), so it scores impg against its own notion of spanning. This is by design, and flank 500 bp or 2 kb gives the same conclusion (Check 2).
- Both minimap2 primary chains and the FastGA 1:1 filter keep one best copy in paralog regions, so they can agree for the same reason. The wfmash truth, which has no primary/secondary flag, gives the same direction.
The gene coordinates come from a minimap2 asm5 alignment of R64 onto S288C#0, which neither tool sees.

## Causes I checked

- What `-d 40k` adds over `-d 10k` (review/r05-audit.py, review/tables/audit.gain40k.tsv): 147 pairs, 132 true and 15 false. It removes none. 12 of the 15 false pairs have no contig that aligns both flanks in colinear order in the truth (for example tile100k:unique:003 in BHH#0, where `-d 40k` reports chrIII:114996-206061), so `-d 40k` there joins pieces across a rearrangement. True calls whose support interval misses the truth homolog: 626 at `-d 10k` and 626 at `-d 40k`.
- What the insertion > 20 kb pairs are (review/tables/audit.ins20k.tsv, review/r07-events.py, review/tables/events.tsv): tuning 24 pairs, 11 events, 6 S288C sites. Holdout 7 pairs, 6 events, 6 sites. `-d 40k` calls 9 of 11 tuning events and 4 of 6 holdout events, `-d 25k` calls 6 and 3.
- Where the bp precision cost comes from (review/r08-bpcost.py, review/tables/bpcost.tsv): `-d 40k` adds 5,290,374 query bp outside the truth over `-d 10k`, 4,925,020 of them in 30 regions, and 7 regions at S288C#0#chrXIV:559774-598648 alone add 4,241,463 bp (YNL017C, YNL018C, YNL019C, YNL033W, YNL034W and two 5 kb tiles). The site is on an even chromosome, so the tuning half does not show it (tuning bp precision 0.9910 at `-d 10k`, 0.9905 at `-d 40k`).
- SYNG missed pairs: I read the classification in 09-causes.py and recomputed the total (17,608), not the split into no interval, short and split.

Not checked: why FastGA leaves the MAL1 insertion unbridged, why SYNG reports no interval for 9,781 tuning pairs.

## Counts per class

- Numbers: 27 checked, all match. About 100 other README numbers not checked.
- Causes: 4 checked (the 147 `-d 40k` gains, the insertion > 20 kb pairs, the bp precision cost, the SYNG missed total). 2 not checked (the FastGA MAL1 gap, the SYNG missing intervals).
- Methods: 13 simulated events checked, all correct, plus the full reproduction of truth.tsv. Not checked: the truth bp intervals against a known answer.
- Choices: 7 checked (flank size, flank coverage, insertion cap, inversions, aligner, split, tie rule) with 13 truth variants, 4 splits and 4 tie widths. 4 not checked (haplotype set, gene length filter, tile quotas, SYNG settings).

## To decide

- Merge distance for alignments in 05-region.sh. Problem: `-d 40k` bridges insertions for the spanning call but also joins copies up to 40 kb apart into one query interval, for example YNL017C in ALI#2 becomes one 32,838 bp interval. Options: keep `-d 40k` (gains 9 of 11 tuning events above 20 kb, holdout bp precision 0.9830), use `-d 25k` (same 5-20 kb gain, 6 of 11 events above 20 kb, holdout bp precision 0.9888), or use `-d 40k` only for refine and a smaller `-d` for query, GFA and similarity (keeps both, at the cost of two settings in the paper commands). Recommendation: check the CUP1, ENA, ASP3 and MAL1 query intervals at `-d 10k` and `-d 40k` in 05-region outputs before keeping `-d 40k` for every subcommand.
- Wording of the evidence. Problem: "18/24 and 5/7" reads as 31 independent insertions, while it is 17 events at 12 sites, 18 tuning pairs from MAL1 alone. Options: report events and sites next to pairs (honest, smaller numbers), or keep pairs (matches the table). Recommendation: report events and sites.
