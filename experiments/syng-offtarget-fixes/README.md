# syng-offtarget-fixes

Problem: SYNG queries return copies of Ty transposons and subtelomeric repeats on other chromosomes (yeast11, 129 S288C#0 100 kb tiles: 35.34 Mb on other chromosomes, FastGA 2.12 Mb).
We test two fixes on lambda01 (cores 64-127, 2026-12-21, shared machine, so wall times are noisy; user CPU is in the run directories).

Fix A, impg branch feat/syng-scaffold-flank (de62091, on feat/syng-min-scaffold-mass 6b3c7e9, from main 9d150ec): with `--syng-min-scaffold-mass M`, impg reads syncmer anchors up to M bp past each query edge, applies the scaffold-mass and anchor-count tests to these longer chains, then cuts the chains back to the query.
A homolog of length at least M that overlaps the query has at least M bp inside the extended window, so M per side is the smallest flank that cannot drop it.
Settings `flank<M>`; `inside<M>` is 6b3c7e9 (floor on chains inside the query only).

Fix B, seed frequency filters that exist on main: `--syng-seed-drop-top-fraction` (`frac<f>`) and `--syng-seed-max-occurrences` set to c x 2 x N haplotypes (`cap<c>`, N = 11 on yeast11, 48 on sub48, same c on both).
impg counts each syncmer in both GBWT orientations (src/syng.rs:4275-4277, forward plus reverse `syngBWTmatchStart` counts); on yeast11 chrV:100000-102000, 49 of 107 query syncmers have count 12 = 2 x 6 S. cerevisiae haplotypes.
A per-haplotype cap needs no new code for a fixed panel; a cap that follows the panel by itself would need a new field in `SyngSeedFilter` (src/syng.rs:2019-2033), the panel's haplotype count in the cap test (src/syng.rs:5245-5251 and the second seeding path at :5552-5561), and an option in src/main.rs:4430-4466.

## Scripts
- 00-build.sh: build de62091 on lambda01.
- 01-yeast11.sh, 02-compare-yeast11.py: yeast11 tiles and 2 kb / 5 kb windows of window-offtarget c4a2e65, vs the FastGA projection.
- 03-sub48.sh, 04-eval-sub48.py: sub48, 7,191 regions and minimap2 truth of syng-vs-paf-settings (read only), `-d 10k`, `--syng-max-chain-gap 50000`; tuning half chrI, III, V, VII, IX, XI, XIII, XV, holdout the even chromosomes.
- 05-sweep.sh: all settings (tables/settings.*.txt); 06-profile.sh: stage times of the flank.

## Results (sub48, 47 haplotypes, S288C#0 not scored)
Base `f0` = main without seed filters; `frac0005` = main defaults (q.bed and r0.sup identical to syng-vs-paf-settings syng.g50000.d10k on 9d150ec).
Removed rows: rows of `f0` that a setting no longer outputs, true when they overlap the truth interval of their region and haplotype.

| setting | half | off-chromosome Mb | spanning precision | spanning recall | bp recall | removed rows true / false | query CPU s |
|---|---|---|---|---|---|---|---|
| f0 | tuning | 223.49 | 0.9789 | 0.8069 | 0.8841 | 0 / 0 | 504 |
| frac0005 (main) | tuning | 225.00 | 0.9789 | 0.8069 | 0.8838 | 4 / 291 | 513 |
| frac05 | tuning | 138.61 | 0.9799 | 0.7911 | 0.8778 | 2,014 / 20,634 | 270 |
| cap3 | tuning | 23.31 | 0.9902 | 0.8026 | 0.8780 | 793 / 50,718 | 167 |
| flank10000 | tuning | 37.96 | 0.9913 | 0.8002 | 0.8767 | 3,612 / 52,704 | 1,081 |
| PAF -d 10k | tuning | 18.99 | 0.9599 | 0.9776 | 0.9760 | not comparable | 12 s wall |
| f0 | holdout | 379.76 | 0.9771 | 0.8165 | 0.8882 | 0 / 0 | 504 |
| cap3 | holdout | 40.93 | 0.9895 | 0.8093 | 0.8775 | 1,808 / 86,622 | 167 |
| flank10000 | holdout | 35.46 | 0.9899 | 0.8090 | 0.8800 | 4,647 / 94,610 | 1,081 |
| PAF -d 10k | holdout | 33.00 | 0.9622 | 0.9783 | 0.9751 | not comparable | 12 s wall |

Holdout spanning recall per stratum (f0 / cap3 / flank10000): unique 0.8243 / 0.8233 / 0.8234, Ty 0.8217 / 0.7239 / 0.8184, subtelomere 0.6791 / 0.5764 / 0.5542.
All settings, strata and haplotype sets (all47, cer42, non5): tables/sub48.tsv; yeast11: tables/yeast11.tsv; flank cost: tables/profile.yeast11.tsv.

Transfer across panel sizes (other-chromosome bp of the 100 kb tiles on yeast11, of the tuning half on sub48): cap3 35.34 -> 3.28 Mb (-91%) and 223.49 -> 23.31 Mb (-90%); frac05 35.34 -> 8.40 Mb (-76%) and 223.49 -> 138.61 Mb (-38%).
Short windows on yeast11 (100 x 2 kb): windows with a non-self row f0 100, cap3 99, flank10000 97, inside10000 0; other-chromosome bp 1,359,239 / 132,917 / 10,217 / 0 (FastGA 58,143).
Flank cost on the 100 x 2 kb windows (-t 1, summed SYNG_PROFILE stages): anchor emission 0.35 s at floor 0, 3.25 s at 10 kb (anchors 37,394 -> 435,506); refinement 1.46 s -> 0.04 s.
