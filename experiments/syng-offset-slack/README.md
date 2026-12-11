# syng-offset-slack

Question: can SYNG walk seeds survive small indels if each step may differ from the query spacing by a few bp (`--syng-seed-offset-slack N`, impg branch `feat/syng-seed-offset-slack`), and would a gapped seed (4 or 3 of 5 syncmers) help?

All runs are on lambda01 in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-offset-slack` (W). Scripts are copied to `W/scripts`; tables in `tables/` and the figure in `fig/` here are copies of `W/tables` and the local figure output.

## Scripts, in run order

| script | what it does |
|---|---|
| `config.sh` | paths, builds, slacks `0 1 2 4 8`, `--syng-max-chain-gap 30000`, 16 parallel queries (`P`) on cores 0-63 (`CORES`); `WIN` (tile file), `P` and `CORES` can be overridden |
| `00-build.sh` | builds impg main 600729c, `feat` (the branch) and `diag` (branch plus a local diagnostic commit that prints, per walk seed, the contigs hit at slack 0, 1, 2, 4, 8) from a git bundle |
| `01-setup.sh` | yeast11 and yeast11-cer FASTA, tiles, SYNG indexes (impg main) |
| `query.sh` | runs one impg build on every tile (`-d 0`, BED), with per-query wall time, user CPU and peak RSS (`timed.py`) and a `.done` file that records whether the run shared the machine with the other runs (`CONCURRENT`) |
| `02-runs.sh` | yeast: diag run, SYNG main and slack 0-8 on yeast11-cer (defaults) and yeast11 (`--syng-seed-drop-top-fraction 0`), impg on the FastGA PAF and TPA of the 2026-12-10 `impg align` run, identity checks |
| `yeast-tables.sh` | yeast tables: `score.py` on yeast11-cer and yeast11 (truth `y_paf`), `compare.py` PAF vs TPA, `diag.py` |
| `05-test.sh` | the branch unit tests (`cargo test --lib syng::`) |
| `06-yeast-steps-gapped.sh` | syncmer dump of yeast11 (`syncmers.c`, same selection as impg), step distribution (`steps.py`), gapped-seed ceiling (`gapped.py`) |
| `h01-data.sh` | human set: CHM13, HG002 paternal and maternal, HG00097#1, HG01346#1, chr1, chr9, chr19, chrX from the HPRC r2 AGC; CHM13 annotations; SYNG index; FastGA all-vs-all with `impg align` as PAF and as TPA |
| `h02-tiles.py` | 40 CHM13 100 kb tiles: 8 each unique, SD, VNTR, alpha satellite, HSat2/3 |
| `h03-runs.sh` | human: the same runs, scoring, PAF vs TPA comparison, diagnostic, step distribution with CHM13 annotation, gapped-seed ceiling; skips finished runs and finished step and gapped tables |
| `h04-parallel.sh` | after `h_N1`, runs `h_N2`, `h_N4`, `h_N8`, `h_paf`, `h_tpa` at the same time on their own 32-core ranges, the human syncmer dump, then `h03-runs.sh` again |
| `h05-steps-gapped.sh` | human `steps.py` and `gapped.py` as soon as the dump exists |
| `score.py` | recall per target group against impg on the PAF, noise (other chromosomes, split end/internal as experiments/window-offtarget), wall time and user CPU, RSS, index bytes, concurrency, per tile class |
| `compare.py` | impg on TPA vs impg on PAF: identical rows, rows only in one, bp of the symmetric difference, examples |
| `diag.py` | splits seed x haplotype misses at slack 0 into recovered at slack <= 1, 2, 4, 8 and node failures |
| `steps.py` | histogram of distances between consecutive syncmer starts; every step > 55 bp with its non-ACGT bases and annotation |
| `gapped.py` | for missed forward seeds, the most seed syncmers present in order on one strand with spacing within +-8 bp (ceiling of a gapped seed); validates its exact match against impg |
| `fig.py` | the figure: a) syncmer steps, b) recall by slack, c) gapped-seed ceiling, d) query time, e) index size, f) human noise by region class |
| `run.sh` | the yeast chain: build, setup, runs, `yeast-tables.sh` |
| `tpa_vs_paf.py` | for every BED end where impg on TPA and impg on PAF differ: finds the `-o paf` line that makes the end and its tile boundary, re-queries a window of +-300, 3000 or 30000 bp around the boundary, compares the two alignment paths between their common points (edit cost of each, optimal edit cost by dynamic programming, exact bases) and names the FastGA PAF records each path follows; cause is one of "same path, projection differs", "different record", "equal-cost alternative", "TPA path cheaper", "TPA path costlier" |
| `07-tpa-settings.sh` | writes the yeast11 PAF as TPA with max complexity 32 (the `impg align` default) and 0 (`tpa-write/`, tpa crate rev 455663a, the one sweepga 6b0125f uses), indexes and queries both, compares with impg on PAF |
| `tpa-write/` | `tpa-write IN.paf OUT.tpa TYPE MAX_COMPLEXITY`, a wrapper of `tpa::paf_to_tpa` |
| `09-human-tpa-mc0.sh` | writes the human5 PAF as TPA with max complexity 0, indexes and queries it with the fix build, compares with impg on PAF (fix build) |
| `10-pr-checks.sh`, `11-pr-checks2.sh`, `12-pr-variants.sh` | PR checks of the fix branches: the new test fails on main and passes on the fix, rustfmt and clippy compared with main, full test suites |
| `13-tpa-check.sh` | `[SETS="human yeast"] 13-tpa-check.sh NAME REF`: builds impg REF, indexes and queries PAF, default TPA and TPA max complexity 0, compares (`tables/NAME.*_vs_*.tsv`), runs `tpa_vs_paf.py` |
| `08-tpafix.sh` | builds impg branch `fix/tpa-paf-projection` (unit tests), re-indexes the yeast PAF, TPA, TPA max complexity 0 and the human PAF and TPA, queries all tiles, compares into `tables/fix.*.tsv` |

Group files: `yeast11.groups`, `yeast11-cer.groups`, `yeast11-diag.groups`, `human5.groups`, `human5-diag.groups` (haplotype to group; the query haplotype is left out of the diag files).

## Why impg on TPA and impg on PAF differ (2026-12-10 and 2026-12-11)

Tables `*.tpa_vs_paf.tsv` (one row per differing BED end: edit cost of each path, optimal edit cost, cause, records followed, operations and bases), `yeast.paf_vs_tpa_mc0.tsv`, `yeast.paf_vs_tpa_mc32.tsv`, `fix.*.tsv` (impg branch `fix/tpa-paf-projection`), `tpa-write.stats` and `tpa-index.stats` (timed.py: label, exit, wall s, user s, sys s, max RSS KiB). The logs of the two human `tpa_vs_paf.py` runs were overwritten by a stopped restart, the tables are complete.

| comparison | impg | differing BED rows (each side) | causes of the differing ends |
|---|---|---|---|
| yeast PAF vs TPA (`impg align` TPA, max complexity 32) | main a37c3ee | 8 | 4 equal-cost alternative, 4 different record (mirror record A to B vs B to A) |
| yeast PAF vs TPA max complexity 0 | main | 16 | 14 same path, projection differs (pure insertion at the tile edge dropped by TPA projection), 2 different record |
| yeast PAF vs TPA max complexity 0 | fix | 0 | |
| yeast PAF vs TPA | fix | 9 | 11 ends, all equal edit cost (5 follow no record, 6 coincide with the mirror record) |
| human PAF vs TPA | main | 14 | 17 ends: 10 TPA path cheaper than the FastGA path, 5 equal-cost alternative, 2 different record |
| human PAF vs TPA | fix | 11 | 14 ends: 10 TPA path cheaper, 4 equal-cost alternative |
| human PAF vs TPA max complexity 0 | fix | 0 | |

No end has a TPA path costlier than the FastGA path. TPA size for exact CIGARs (max complexity 0): yeast 51,058,543 vs 5,165,958 bytes (9.9 times), human 6,978,747,919 vs 414,870,132 bytes (16.8 times, the PAF is 27,090,246,616 bytes); human write 142 s wall, index 287 s wall.

## After the merge of pangenome/impg PR #398 (ba8bd45, 2026-12-11)

PR #398 has only the projection fix (pure insertion at a range end) and its test, with no change to the record ranking. With ba8bd45, impg on PAF gives the same 523 rows as main a37c3ee on the 40 human tiles (`merged.h_paf_vs_merged_h_paf.tsv`), and impg on default TPA gives the same 523 rows as main too. PAF vs default TPA: 509 rows identical, 14 differ on each side, in 8 tiles (`merged.merged_h_paf_vs_merged_h_tpa.tsv`). PAF vs TPA max complexity 0: 2 rows differ (the mirror-record ranking, `merged.merged_h_paf_vs_merged_h_tpa_mc0.tsv`). Both impg inputs are byte-identical to the main runs, so `merged.human.tpa_vs_paf.tsv` is a copy of `human.tpa_vs_paf.tsv` (main). We stopped the re-run of `tpa_vs_paf.py` on ba8bd45 after 2 h, at 3 of 14 ends. The 14 differing ends shift by 1 bp (4 ends), 2 bp (1), 5 bp (7), 6 bp (1) and 10 bp (1). By alignment-line pair (17 rows): 10 TPA path cheaper than the FastGA path, 5 equal-cost alternative, 2 different record of equal cost. The yeast check could not run because the yeast11 FASTA and FastGA PAF and TPA on lambda01 were deleted on 2026-12-11 around 07:25 MST. `scan.*` tables are the same check on the PR head before the merge (60aff2b).
