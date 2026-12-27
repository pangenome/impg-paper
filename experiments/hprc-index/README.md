# HPRC release 2: impg index and queries against Shredtools (E1, E2)

Question: how much does it cost to index all 466 HPRC release 2 TPA (tracepoint alignment) files with impg, and how fast does a region query run, next to the Shredtools multi-MUM index of the same pangenome?

## Setup

- impg main 9d150ec (`/moosefs/guarracino/tools/impg-main-9d150ec/impg`, built on octopus01 by `scripts/00-build.sh`, PORTABLE=1).
- Shredtools v0.2.0 (GitHub tag, 3962c32, 2026-12-18) with mumemto 1.4.2 and numpy 2.4.6, conda env `/moosefs/guarracino/tmp/impg-paper/hprc-index/shredtools-env` (`scripts/01-env.sh`). Bioconda has only 0.1.0.
- impg input: the 466 released TPA files (`/moosefs/guarracino/HPRCv2/tpas`, 25,070,431,026 bytes, 389,234,668 records), copied to local disk. PAF input for E1: the 466 merged PAF (`/moosefs/guarracino/tracepoints/hprcv2-25k-pafs`, 389,234,668 records, `tables/paf_records.tsv`).
- Shredtools input: the published HPRC r2 index `s3://genome-idx/mumemto/hprc/hprcv2_enhanced_merged.bumbl` (31,371,728,522 bytes, 8,103,249 multi-MUMs, 476 sequences), `.bumbl.bi` and `hprcv2.lengths`. This is the index of the Shredtools README demo.
- Regions: 100 random CHM13 regions per size, 10 kb, 100 kb, 1 Mb, 10 Mb, chr1-22 and X, seed 42 (`scripts/02-regions.py`, `tables/regions.tsv`). Shredtools uses `-s 0` (CHM13 is sequence 0).
- Queries run one at a time with one thread: `impg query -i INDEX --alignment-list ... -r REGION -o bed -d 10000 -t 1`, exact mode with `--sequence-list` (466 FASTA), approximate mode with `--approximate`, and `shredtools extract BUMBL -s 0 -r REGION -l LENGTHS`. GNU time 1.9 gives wall time and peak RSS.
- Hosts: octopus09 and octopus10 (same CPU, AMD EPYC 7402P, 48 threads, 377 GB). Each impg vs Shredtools comparison ran on one host. octopus08 ran the PAF index and PAF queries (E1 only).

## Numbers of impg main 46ffa18 (user 2026-12-26, `scripts/14-main.sh`, `tables/main-46ffa18/`)

The tables E2 below are of impg 9d150ec, which read a side file of every TPA for each record. impg main 46ffa18 stores byte offsets in its index and needs no side files. octopus09 with no other job, same 466 TPA and 400 regions.

| step | impg 46ffa18 | Shredtools v0.2.0 |
|---|---|---|
| index, 48 threads, files out of the page cache | 168.99 s, 121,811,480 KiB | |
| index, 48 threads, files in the page cache (2 runs) | 135.75 and 132.84 s, 123,282,728 and 123,618,260 KiB | |
| index file | 33,477,139,154 bytes | |

One query per region, 1 thread, medians of the regions that got an answer (wall time, peak memory):

| region | impg approximate | impg exact | Shredtools | regions answered by Shredtools |
|---|---|---|---|---|
| 10 kb | 0.10 s, 85,570 KiB | 2.51 s, 528,230 KiB | 0.71 s, 123,872 KiB | 93 of 100 |
| 100 kb | 0.09 s, 80,500 KiB | 3.16 s, 542,234 KiB | 0.71 s, 123,672 KiB | 91 of 100 |
| 1 Mb | 0.10 s, 80,764 KiB | 3.80 s, 569,390 KiB | 0.74 s, 147,160 KiB | 96 of 100 |
| 10 Mb | 0.15 s, 81,516 KiB | 3.95 s, 595,472 KiB | 0.74 s, 146,642 KiB | 90 of 100 |

impg answered 100 of 100 regions of every size in both modes.

## Numbers of impg a5e607e, for the paper (2026-12-27, `scripts/14-main.sh`, `tables/main-a5e607e/`)

`14-main.sh submit a5e607e` runs the same measurement with another impg commit. a5e607e is the head of pull request 473 (the smaller index), merged into main as aba9afa with the same source tree. octopus09 with no other job, same 466 TPA and 400 regions, tables read with `experiments/supp-correctness-cost/08-figure.py`.
The binary `/moosefs/guarracino/tools/impg-main-a5e607e/impg` is the portable build impg-idx5816381, whose source tree is that of a5e607e (git tree 11ec85921182b99af3855cd181a61aff46b410b9, `BUILD.txt` beside it).

| step | impg 46ffa18 | impg a5e607e |
|---|---|---|
| index, 48 threads, files out of the page cache | 168.99 s, 121,811,480 KiB | 146.50 s, 95,040,792 KiB |
| index, 48 threads, files in the page cache (2 runs) | 135.75 and 132.84 s, 123,282,728 and 123,618,260 KiB | 107.51 and 110.16 s, 100,623,424 and 97,010,472 KiB |
| index, median of the 3 runs | 135.75 s, 123,282,728 KiB | 110.16 s, 97,010,472 KiB |
| index file | 33,477,139,154 bytes | 19,054,688,486 bytes |

One query per region, 1 thread, medians of the regions that got an answer (wall time, peak memory):

| region | impg approximate | impg exact | Shredtools v0.2.0 | regions answered by Shredtools |
|---|---|---|---|---|
| 10 kb | 0.08 s, 73,616 KiB | 3.23 s, 528,140 KiB | 0.73 s, 123,760 KiB | 93 of 100 |
| 100 kb | 0.07 s, 69,754 KiB | 3.87 s, 534,122 KiB | 0.72 s, 123,716 KiB | 91 of 100 |
| 1 Mb | 0.08 s, 69,518 KiB | 4.80 s, 560,116 KiB | 0.72 s, 147,200 KiB | 96 of 100 |
| 10 Mb | 0.12 s, 70,140 KiB | 4.87 s, 582,224 KiB | 0.75 s, 146,300 KiB | 90 of 100 |

impg answered 100 of 100 regions of every size in both modes. All 1,200 BED files are the same as with 46ffa18.
The exact mode took longer than with 46ffa18 (3.23, 3.87, 4.80 and 4.87 s against 2.51, 3.16, 3.80 and 3.95 s). The reading of the sequences from network storage causes this, not impg. The measurement is in `experiments/supp-correctness-cost/README.md`.

## A smaller index (user 2026-12-26, `scripts/15` to `20`, `tables/entry-size/`)

Question: impg keeps one entry per alignment in memory and on disk. Which bytes of it are not needed, and what do time, memory and disk become without them?
Two copies of the target coordinates and 8 bytes of padding go away in memory (64 to 48 bytes per tree node, "28 byte entries"). On disk an entry then holds the difference from the previous start and the lengths instead of the ends ("shorter entries", index format IMPGIDX6). impg branch `perf/index-entry-size` (3b5073f, bb143ba), measured against impg main 46ffa18.
The new program reads the old indexes.

| | 46ffa18 | 28 byte entries | shorter entries |
|---|---|---|---|
| index of the 466 TPA, bytes | 33,477,139,154 | 23,980,661,546 | 19,054,688,486 |
| index of the 466 TPA, 48 threads, median of 3 | 137.69 s, 121,199,288 KiB | 114.00 s, 92,927,904 KiB | 111.34 s, 93,155,040 KiB |
| load every tree (`impg stats`, 48 threads), median of 3 | 9.90 s, 4,660,172 KiB | 8.39 s, 4,164,060 KiB | 7.77 s, 4,294,600 KiB |
| approximate query, 10 kb, 100 kb, 1 Mb, 10 Mb, medians of 300 | 0.10, 0.09, 0.10, 0.14 s | 0.08, 0.08, 0.08, 0.13 s | 0.09, 0.08, 0.09, 0.13 s |
| exact query, 10 kb, 100 kb, 1 Mb, 10 Mb, medians of 100 | 2.25, 2.81, 3.37, 3.57 s | not run | 2.26, 2.83, 3.39, 3.46 s |
| transitive query, 2 steps, 10 kb, 48 threads, median of 100 | 0.61 s, 2,288,196 KiB | not run | 0.51 s, 1,773,222 KiB |
| index of 48 yeast haplotypes (FastGA PAF), bytes | 50,103,538 | 36,664,304 | 29,006,888 |
| same, 48 threads, median of 5 | 4.03 s, 433,524 KiB | 3.97 s, 366,996 KiB | 3.90 s, 369,080 KiB |
| tiles of S288C on 48 haplotypes, 2 steps, 1 thread, median of 5 | 42.03 s, 95,636 KiB | 42.59 s, 76,944 KiB | 40.84 s, 76,972 KiB |

Same output: every query of the table (`cmp`, 1,700 region sets), 111 of 111 files of all commands on yeast (`16-entry-equal.sh`, 6,326,618 rows) and 222 of 222 files of `untangle`, `depth`, MAF, FASTA, VCF and `impg graph` (`18-entry-equal-rest.sh`, 31,058,687 rows), also when the new program reads an index written by 46ffa18.

### Final code on every pangenome that we tried (user 2026-12-27, impg PR 473, `scripts/19-entry-final.sh`, `scripts/20-entry-yeast.sh`)

impg main 5816381 against the branch at a5e607e (merged into main as aba9afa on 2026-12-27). Index of the 466 HPRC files on octopus09 alone, 48 threads, median of 3: 130.01 s and 120,746,592 KiB against 107.42 s and 95,737,108 KiB.

| pangenome | alignments | format | index of main, bytes | index of the branch, bytes | change |
|---|---|---|---|---|---|
| 466 files of HPRC release 2 | as published | TPA | 33,477,139,154 | 19,054,688,486 | -43.1% |
| 48 yeast haplotypes | fastga.none | PAF | 50,103,530 | 29,006,880 | -42.1% |
| 48 yeast haplotypes | wfmash.giant_0.99 | PAF | 524,223 | 384,747 | -26.6% |
| 48 yeast haplotypes | wfmash.none | PAF | 7,132,381 | 4,879,479 | -31.6% |
| 48 yeast haplotypes | wfmash.tree_5_2_0.05 | PAF | 1,342,902 | 948,386 | -29.4% |
| 12 yeast haplotypes, `impg align` of 2026-12-12 | fastga.none | 1ALN | 5,129,108 | 2,756,520 | -46.3% |
| 12 yeast haplotypes, `impg align` of 2026-12-12 | fastga.none | PAF | 5,363,934 | 3,002,112 | -44.0% |
| 12 yeast haplotypes, `impg align` of 2026-12-12 | fastga.none | TPA | 5,133,758 | 2,737,120 | -46.7% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | fastga.none | 1ALN | 1,848,460 | 1,002,272 | -45.8% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | fastga.none | PAF | 1,946,412 | 1,138,674 | -41.5% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | fastga.none | TPA | 1,867,900 | 1,041,088 | -44.3% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.giant_0.99 | 1ALN | 531,690 | 312,592 | -41.2% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.giant_0.99 | PAF | 114,430 | 82,948 | -27.5% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.giant_0.99 | TPA | 108,952 | 76,386 | -29.9% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.none | 1ALN | 1,680,404 | 936,570 | -44.3% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.none | PAF | 310,074 | 216,420 | -30.2% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.none | TPA | 292,458 | 195,426 | -33.2% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.tree_5_2_0.05 | 1ALN | 1,256,349 | 710,175 | -43.5% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.tree_5_2_0.05 | PAF | 251,357 | 176,277 | -29.9% |
| 12 yeast haplotypes, `impg align` of 2026-12-11 | wfmash.tree_5_2_0.05 | TPA | 237,795 | 160,291 | -32.6% |

## E2: index (impg 9d150ec)

| host | tool | input | threads | wall | peak RSS | index bytes |
|---|---|---|---|---|---|---|
| octopus09 | impg | 466 TPA | 48 | 1,171 s | 121,884,152 KiB | 33,422,333,766 + 1,549,878,636 (466 `.tpa.idx`) |
| octopus10 | impg (replicate, host loaded) | 466 TPA | 48 | 1,220 s | 118,279,136 KiB | 33,422,333,766 + 1,549,878,636 |
| octopus09 | Shredtools `index --multi` | bumbl | 1 (Python) | 150 s | 67,976,892 KiB | 54,339,192 (`.bumbl.bi`, md5 e6b30c3e = published) |
| octopus08 | impg (E1) | 466 PAF | 48 | 490 s | 116,112,272 KiB | 36,260,479,680 |

- impg dropped 277,828 entries that shared an edge with a better one, with TPA and with PAF.
- The Shredtools index needs the 31.4 GB bumbl, which Mumemto computes (not timed here). The impg index needs the alignments (not timed here).
- The 48-thread impg runs started with the 466 `.tpa.idx` side files present. We built them serially in 21.6 min (13:17:27 to 13:39:03 UTC, `logs/octopus09/stopped`).
- Without the side files, 48 threads rebuild the same `.tpa.idx` concurrently: on octopus07 the GRCh38 `.tpa.idx` was rebuilt 1,826 times in 7 min and was 0 bytes when we stopped the run (`logs/octopus07.impg.tpa.t48.race.err.gz`).
- impg at 1 thread did not finish: we stopped it after 1:13:41 with 589.7 GB read (`logs/octopus09/stopped/impg.tpa.t1.stopped.txt`). The rerun from scratch (`scripts/08-run.sh`, step `index.tpa1`) is stopped: user decision 2026-12-21, driver killed before the step started, no rows.

Cause of the TPA cost (code read, impg 9d150ec and tpa 455663a): `collision_rank` and every query read records through `with_tpa_reader`, which caches one TPA handle per thread. Each switch to another file calls `TpaReader::new`, which loads that file's whole `.tpa.idx` and string table. The 48-thread TPA index spent 20,979 s in the kernel against 673 s for PAF, and one 1 Mb TPA query read 11 GB in 80 s.

## E2: queries (impg 9d150ec, median wall time, `tables/query_summary.tsv`)

| region | Shredtools (octopus09) | impg TPA approximate (octopus09) | impg PAF (octopus08) |
|---|---|---|---|
| 10 kb | 0.67 s | 5.34 s | 0.38 s |
| 100 kb | 0.66 s | 6.15 s | 0.36 s |
| 1 Mb | 0.69 s | 9.98 s | 0.49 s |
| 10 Mb | 0.68 s | stopped, defect build (partial rows in raw table) | 1.47 s |

- Shredtools gave no interval for 30 of 400 regions. For 16 (10 kb 3, 100 kb 5, 1 Mb 1, 10 Mb 7, all our regions on chromosome X) it found no multi-MUM on at least one side. For 14 (10 kb 4, 100 kb 4, 1 Mb 3, 10 Mb 3) the two closest lay on two chromosomes. Its median margin is 0 bp, but in 16 of the 93 answered 10 kb regions the two margins add up to at least 10 kb.
- Peak RSS per query: Shredtools 120-143 MB median, impg 79-127 MB median.
- impg exact TPA timed queries: stopped (user decision 2026-12-21, driver `13-octopus10-b.sh` killed before they started, no rows). The 10 Mb approximate queries were stopped too (user, 2026-12-21: stopped, defect build), partial rows in `tables/raw/octopus09/query.impg.tpa.approx.tsv`.
- Contention: other jobs (cooler, wfmash, bowtie2) ran on octopus09 in 171 of 292 load samples and on octopus10 in 257 of 290 after 15:58 UTC (`logs/*/load.*.tsv`). The octopus09 Shredtools and 10 kb and 100 kb approximate runs finished before 15:58. The octopus10 Shredtools replicate gave medians 0.69-0.70 s.

## E1: TPA equals PAF (`tables/e1_summary.tsv`, `tables/e1_regions.tsv`)

Exact TPA queries (octopus10, untimed, 16 at once) against PAF queries (octopus08), rows compared as whole BED lines.

| region | regions | identical regions | rows TPA | rows PAF | identical rows | largest end shift |
|---|---|---|---|---|---|---|
| 10 kb | 100 | 99 | 49,988 | 49,988 | 49,984 | 5 bp |
| 100 kb | 100 | 96 | 65,210 | 65,210 | 65,148 | 55 bp |
| 1 Mb | 100 | 98 | 99,048 | 99,048 | 99,036 | 25 bp |
| 10 Mb | 97 (3 running) | 94 | 118,975 | 118,975 | 118,958 | 18 bp |

Every region gives the same number of rows. The differing rows move one end by 1-55 bp, as expected from TPA tracepoints with edit-distance complexity 128 (notes 2026-12-11: equal-cost or cheaper alternative paths).

## Scripts

`00-build.sh` build, `01-env.sh` Shredtools env, `02-regions.py` regions, `03-stage.sh` inputs, `04-index.sh` index runs, `05-query.sh` timed queries, `06-count-paf.sh` PAF records, `07-aggregate.py` tables, `08-run.sh` octopus09 driver, `09-e1-paf.sh` octopus08 PAF, `10-octopus10.sh` and `13-octopus10-b.sh` octopus10 drivers, `11-load-sampler.sh` load log, `12-e1-exact.sh` E1 exact queries, `14-main.sh` one impg commit against Shredtools (`submit COMMIT`), `15-entry-build.sh` to `18-entry-equal-rest.sh` the smaller index. Run directory: `/scratch/guarracino/tmp/impg-paper/hprc-index` on each host.
