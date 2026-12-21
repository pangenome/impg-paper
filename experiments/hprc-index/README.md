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

## E2: index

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

## E2: queries (median wall time, `tables/query_summary.tsv`)

| region | Shredtools (octopus09) | impg TPA approximate (octopus09) | impg PAF (octopus08) |
|---|---|---|---|
| 10 kb | 0.67 s | 5.34 s | 0.38 s |
| 100 kb | 0.66 s | 6.15 s | 0.36 s |
| 1 Mb | 0.69 s | 9.98 s | 0.49 s |
| 10 Mb | 0.68 s | stopped, defect build (partial rows in raw table) | 1.47 s |

- Shredtools found no bounding multi-MUMs for 16 of 400 regions (10 kb 3, 100 kb 5, 1 Mb 1, 10 Mb 7). Its median margin is 0 bp, but 20 of 97 answered 10 kb regions have margins of at least 10 kb.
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

`00-build.sh` build, `01-env.sh` Shredtools env, `02-regions.py` regions, `03-stage.sh` inputs, `04-index.sh` index runs, `05-query.sh` timed queries, `06-count-paf.sh` PAF records, `07-aggregate.py` tables, `08-run.sh` octopus09 driver, `09-e1-paf.sh` octopus08 PAF, `10-octopus10.sh` and `13-octopus10-b.sh` octopus10 drivers, `11-load-sampler.sh` load log, `12-e1-exact.sh` E1 exact queries. Run directory: `/scratch/guarracino/tmp/impg-paper/hprc-index` on each host.
