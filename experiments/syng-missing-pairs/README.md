# syng-missing-pairs

Problem: on sub48 SYNG misses many haplotypes that span a region, where the PAF finds them (spanning recall, tuning half, 42 S. cerevisiae haplotypes: SYNG 0.8573, PAF `-d 20k` 0.9786; experiments/syng-vs-paf-settings, commit 0a60bd3).
Example: gene YAL060W (S288C#0#chrI:35421-36872, 1,451 bp). SYNG gives no interval in ACA#0 (truth ACA#0#chrI:25157-26601) and AAR#0#chrI:19298-20729 in AAR#0 (truth 19298-20749).
In both haplotypes the gene is 98.0% and 98.6% identical to S288C (minimap2), and SYNG finds one matching walk seed in AAR#0 and none in ACA#0.

Terms. A syncmer is the k-mer type of SYNG (63 bp here). A walk seed is 5 consecutive query syncmers matched as one path in the SYNG GBWT (`--syng-seed-walk-anchors`, default 5); each match gives 5 anchors. A pair is a region and a haplotype. Spanning: the truth (minimap2 asm20, syng-vs-paf-settings 03-truth.py) aligns 90% of both 1 kb flanks; a tool calls spanning when the haplotype is in the `impg refine --max-extension 0` support output.

All runs are on lambda01, cores 64-127, shared with other jobs (load 56 to 231 on 256 cores), in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-missing-pairs` (W). Settings of every SYNG run: `--syng-max-chain-gap 30000`, `-d 10k`, 8 threads, the SYNG index, regions and truth of syng-vs-paf-settings (read only). Scoring uses the scripts of syng-vs-paf-settings (05-eval.py, 09-causes.py) unchanged.

## Scripts

- config.sh: paths; BASE is impg 9d150ec, FIX is impg branch fix/syng-missing-pairs 3bb2a37.
- 01-build.sh: builds FIX, the debug build (9d150ec plus debug-ends.patch, one DEBUGENDS line per realigned chain) and runs the FIX unit tests (`cargo test --lib syng`: 149 passed, 0 failed). We ran these same steps by hand, not through the script.
- 02-run.sh: one setting on all 7,191 regions, `impg query -o bed` and `impg refine --max-extension 0`, timed.
- 03-identity.sh: local identity of each region to each haplotype (minimap2 2.26 `-x asm20 -c --eqx`, region sequences onto each haplotype).
- 04-classify.py: per missed pair (tuning, cer42), the kind (as 09-causes.py), which single-option runs recover it, identity, contig-end distance, and the cause (rule order in the docstring).
- 05-ends.py, 06-ends.sh: for short intervals, which chain end is short and why, from the DEBUGENDS lines.
- 07-score.sh: 05-eval.py and 09-causes.py on every run, 04-classify.py, tables.
- tables/: metrics.all.tsv (spanning and bp metrics, all regions, cer42, refine off, per run and half), runtime.tsv, causes.tsv, classify.summary.tsv (missed and called pairs by kind, cause, length and identity bins), classify.ablation.tsv (per kind, pairs each run calls, gives an interval to, or calls or leaves within 50 bp), classify.pairs.tsv.gz (one row per missed pair), ends.summary.tsv.

Single-option runs (BASE unless FIX): base (main defaults; q.bed identical to syng-vs-paf-settings syng.g30000.d10k, md5 66df7155), drop0 (`--syng-seed-drop-top-fraction 0`), mca0 (`--syng-min-chain-anchors 0`), walk3 and walk1 (`--syng-seed-walk-anchors 3`, `1`), eb5k (`--syng-extend-budget 5000`), fix (FIX), fix3 (FIX, walk anchors 3), fixcap3 and fix3cap3 (fix and fix3 with `--syng-seed-max-occurrences 288`, the cap3 of syng-offtarget-fixes for 48 haplotypes). slide and slide3 are fix and fix3 from a pre-commit build with the same q.bed md5 (30b9c463, ce297654).

## 1. The 9,781 pairs with no SYNG interval (tuning, cer42)

| cause (first rule that holds) | pairs | recovered by | example (region, haplotype) | code (impg 9d150ec) |
|---|---|---|---|---|
| walk seed: no 5-syncmer exact walk on the homolog | 9,062 | walk3 6,439, walk1 only 2,623 | gene:YAL060W in ACA#0, 1,451 bp, identity 0.980 | src/syng.rs:5373-5395 (seeds tiled every 5 syncmers), 5415 (exact GBWT walk), 4285 (exact spacing) |
| no shared syncmer: no run gives an interval, the PAF does | 460 | none | gene:YAL016C-B in ALH_1c#0, 186 bp, no minimap2 local record | src/syng.rs:5057 (query syncmers), 5281 (fewer than 5 kept syncmers: single-syncmer seeds) |
| PAF has no interval either | 165 | none | gene:YAL064C-A in HLJ1#0, 381 bp, identity 0.969 | not an impg cause; 136 of 165 have no minimap2 local record either |
| homolog within 1 kb of a contig end | 93 | none | gene:YAL068W-A in AAR#0, 255 bp, homolog 752 bp from the end of AAR#0#chrI | none found; 87 of 93 have no minimap2 local record (subtelomeric divergence, not the index) |
| minimum chain anchors | 1 | mca0 | gene:YGL195W in AIS#2, 8,019 bp, identity 0.835 | src/syng_transitive.rs:1009-1024, 1286 |
| seed frequency filter | 0 | drop0 recovers none | | src/syng.rs:4659, 5242 |

The missed pairs are divergent and short: of the 9,781, 19.6% have identity >= 0.99 and 45.3% are shorter than 500 bp; of the 105,783 pairs SYNG calls, 83.3% and 6.6%.
The minimum chain of 14 anchors applies only to 100 kb queries: the adaptive minimum is 1 anchor up to 7,215 bp (src/syng_transitive.rs:1009-1024), and mca0 changes recall by 0.0000 (0.8573 / 0.8573 tuning).
Truth check: walk1 gives an interval over the truth homolog for 9,063 of the 9,781 pairs, so the truth homolog is SYNG-reachable for 92.7%; for 165 neither tool finds it.

## 2. Where the short intervals are cut (6,987 pairs short by more than 50 bp)

The debug build (output identical to base on the 1,564 regions, 96,640 rows) prints each realigned chain. Of 7,359 short ends, 7,307 have the outermost anchor more than 1,000 bp from the region edge: refine_ends_only realigns only the `--syng-extend-budget` 1,000 bp next to the anchor and the end never moves further (src/syng_transitive.rs:636-642, 654, 741). 39 ends have no realigned chain (single-anchor chains project inside their anchor, :377-409), 13 end inside the truth after a full realignment. No end is cut by a failed realignment or by a neighbor chain bound (0 each).
YAL060W in AAR#0: one walk seed hits, its 5 anchors end at S288C 35852, 1,020 bp before the gene end, so the right end stops 20 bp short (20729 vs 20749); with all syncmers as seeds the last anchor is at 36820 and the end is 20749.
Extending the ends by alignment to the true boundary, as the PAF does through its CIGAR: eb5k (budget 5,000 bp) calls 6,916 of the 6,987 short pairs, but recall rises only to 0.9204 (tuning) and 0.9295 (holdout), precision falls 0.9790 -> 0.9596 and 0.9772 -> 0.9576, and the query takes 2,044 s instead of 176 s. More anchors fix the same ends at lower cost (fix: 3,959 of 6,987; fix3: 6,352).

## 3. Fix: one walk seed per query syncmer (impg fix/syng-missing-pairs 3bb2a37)

main tiles the walk seeds (syncmers 1-5, 6-10, ...): a matching stretch of 5 to 8 syncmers that crosses a tile edge gives no seed. The fix starts a seed at every syncmer (`run.windows(walk_anchors)`), anchors of overlapping seeds are merged as before (src/syng.rs:5741-5768). Default walk anchors unchanged (5).

All regions, cer42, refine off; tuning / holdout. PAF `-d 20k` from syng-vs-paf-settings.

| run | spanning recall | spanning precision | F1 | bp recall | bp precision | off-chromosome Mb | query wall s / user s | refine0 wall s / user s |
|---|---|---|---|---|---|---|---|---|
| base (main) | 0.8573 / 0.8695 | 0.9790 / 0.9772 | 0.9141 / 0.9202 | 0.9568 / 0.9637 | 0.6484 / 0.5901 | 220.75 / 376.66 | 177 / 581 | 67 / 509 |
| fix | 0.9174 / 0.9304 | 0.9769 / 0.9758 | 0.9462 / 0.9525 | 0.9746 / 0.9813 | 0.5885 / 0.5321 | 288.99 / 482.72 | 281 / 1,294 | 163 / 1,253 |
| fix3 (walk anchors 3) | 0.9722 / 0.9801 | 0.9737 / 0.9730 | 0.9730 / 0.9765 | 0.9877 / 0.9923 | 0.5267 / 0.4803 | 374.76 / 599.61 | 350 / 1,775 | 210 / 1,641 |
| walk3 on main | 0.9570 / 0.9655 | 0.9749 / 0.9740 | 0.9659 / 0.9697 | 0.9839 / 0.9888 | 0.5627 / 0.5071 | 323.00 / 537.26 | 275 / 1,113 | 125 / 970 |
| walk1 on main | 0.9896 / 0.9933 | 0.9702 / 0.9691 | 0.9798 / 0.9811 | 0.9927 / 0.9957 | 0.4304 / 0.3916 | 552.16 / 850.24 | 498 / 2,761 | 317 / 2,474 |
| fixcap3 | 0.9117 / 0.9212 | 0.9886 / 0.9884 | 0.9486 / 0.9537 | 0.9671 / 0.9685 | 0.9423 / 0.9314 | 25.69 / 43.99 | 129 / 537 | 63 / 480 |
| fix3cap3 | 0.9662 / 0.9699 | 0.9847 / 0.9852 | 0.9754 / 0.9775 | 0.9814 / 0.9804 | 0.8838 / 0.8692 | 54.24 / 86.04 | 167 / 678 | 77 / 588 |
| PAF `-d 20k` | 0.9786 / 0.9797 | 0.9941 / 0.9958 | 0.9863 / 0.9877 | 0.9772 / 0.9775 | 0.9908 / 0.9907 | 4.84 / 12.27 | 18 / 17 | 2 / 17 |

The base row is run base2 (same q.bed as base), which ran at the same time as fix and fix3 (8 threads each); fixcap3 and fix3cap3 ran together later; the other runs at other times, so compare user seconds. Peak memory: query 376 MB base, 421 MB fix; refine0 438 MB base, 862 MB fix.
Missed pairs, tuning (causes.tsv): none 9,781 -> 6,461 (fix) -> 2,546 (fix3); short by more than 50 bp 6,987 -> 3,318 -> 748. Extra calls 2,272 -> 2,679 -> 3,236; Ty-stratum precision 0.3189 -> 0.3055 -> 0.2973.

## Overlap with syng-offtarget-fixes

That experiment (seed caps and the scaffold-flank branch de62091) removes off-target copies; this one adds seeds. The two combine: fix3cap3 keeps recall 0.9662 / 0.9699 and brings off-chromosome bp to 54.24 / 86.04 Mb (base 220.75 / 376.66). We did not run the scaffold-flank branch with the fix; its seeding code (src/syng.rs) and this fix touch different functions.
