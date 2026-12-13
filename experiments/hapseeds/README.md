# hapseeds: should `--fastga-haplotype-seeds` become the impg default?

The problem: FastGA drops every k-mer seed whose total frequency reaches the frequency threshold, and in yeast12 a k-mer present once in each of the 12 haplotypes reaches the impg threshold of 12, so FastGA aligns only 1.21 to 1.36 Mb of the 12.16 Mb of S288C nuclear chromosomes to each S. kudriavzevii haplotype.
`--fastga-haplotype-seeds` passes FastGA `-H`, which counts seed frequency per target haplotype (threshold 10 per haplotype).
The sweepga help warns that `-H` can align across chromosomes through repeat copies and recommends `--num-mappings 1:1`, while impg keeps many:many by default.

We ran on lambda01 (2026-12-11, 14:10 to 15:53 MST) with impg a38babd (main, partition fixes #396 and #397), on yeast12 (7 S. cerevisiae, 2 S. paradoxus, 3 S. kudriavzevii haplotypes, 310 contigs, 142,905,323 bp), 4 configurations of the impg all-pairs FastGA alignment:

| config | flags |
|---|---|
| default | none (as `yeast235/02-align.sh` made the paper PAF) |
| mm11 | `--num-mappings 1:1` |
| hapseeds | `--fastga-haplotype-seeds` |
| hapseeds_mm11 | `--fastga-haplotype-seeds --num-mappings 1:1` |

## Scripts (lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds/)
- `00-build.sh`: impg a38babd in a git worktree of the yeast235 clone.
- `01-run.sh CONFIG` (driven by `run-all.sh`): `impg align` exactly as `yeast235/02-align.sh` plus the flags, `paf_stats.py`, `impg index`, `impg depth -b` on the 16 S288C nuclear chromosomes (direct, no `-x`) with `species_depth.py` (experiments/figures), `impg partition -w 100000 -d 20k -o gfa --separate-files --deterministic -t 32`, `impg lace --fill-gaps 2`, `gfa_check.py`, then `03-chrV.sh`.
- `03-chrV.sh CONFIG`: chrV graphs as in experiments/graph-sharing: `impg graph` on chrV.fa with the same flags, and `impg graph -a` on the step 1 PAF cut to chrV, then `sharing_track.py` and `track_stats.py`.
- `02-timing.sh`: 3 more `impg align` runs per configuration in rotated order, PAF md5 compared with the first run.
- `04-stats.sh`, `summarize.py`: the tables below (`results/tables.md`), from `results/*/`.
- Every step runs pinned to CPUs 96-127 (`numactl --physcpubind=96-127 --membind=1`) under `/usr/bin/time -v`.

## Checks
- The default PAF equals the paper PAF byte for byte (md5 bffd4bcf, 43,902 records), and the default chrV numbers equal experiments/graph-sharing (11.6% and 11.4% of S288C chrV bp shared by all 12, S288C chrV aligned to S. kudriavzevii 71,779 to 87,934 bp).
- All 12 replicate PAFs of `02-timing.sh` equal the first run of their configuration (md5).
- The host was shared: 1-minute load average 50 to 253 (256 CPUs) and the pinned CPUs 0.7% to 99.7% busy just before a step (columns in the cost tables), so wall times carry noise. CPU time and peak RSS vary less.

## Result
Haplotype seeds raise the S288C bp aligned to each S. kudriavzevii haplotype from 1,207,376-1,361,893 bp (default) to 10,377,888-10,523,019 bp, and the mean S. kudriavzevii haplotypes per S288C base (impg depth, of 3) from 0.31 to 2.57.
Alone, they also add 82,879 off-chromosome records (1,894 by default, 84,773 with hapseeds) holding 113,333,340 aligned bp (8,868,533 by default), almost all shorter than 10 kb, and the fraction of S. cerevisiae to S. cerevisiae aligned bp on the same chromosome falls from 0.9871 to 0.9081.
With `--num-mappings 1:1` the off-chromosome records drop to 624 (3,277,350 bp) and the same-chromosome fraction rises to 0.9953 (S. cerevisiae pairs) and 0.9994 (S. cerevisiae to S. kudriavzevii), while S. kudriavzevii coverage of S288C stays at 10,127,947-10,149,815 bp and depth at 2.50.
Cost of the alignment: CPU 173 s (default) vs 1,549 s (hapseeds_mm11), peak RSS 1.21 vs 3.43 GB, wall 19 vs 123 s in the first run (medians of 3 replicates under load: 35 vs 128 s).

Example of an off-chromosome alignment that only haplotype seeds make: S288C#0#chrVII:548,807-554,202 (inside GSC2, placed on S288C#0 at 548,516-554,204 by exact match of the SGD R64 gene ends) aligns to CR85#0#chrXII:763,766-769,146 (5,468 aligned bp, 4,388 matches, 80.2%), the S. kudriavzevii region that aligns to S288C FKS1 (S288C#0#chrXII:804,049-809,680), the paralog of GSC2.
The same S288C region also aligns to its ortholog region CR85#0#chrVII:555,774-564,533 (8,927 aligned bp, 7,211 matches, 80.8%).
hapseeds keeps both records, hapseeds_mm11 keeps only the chrVII one, default and mm11 have neither.

The longest off-chromosome record, ABA#0#chrX:0-34,022 on chrXIV of 5 of the 6 other S. cerevisiae haplotypes (all but AIS#2) and of S. paradoxus CBS432#0 (for example S288C#0#chrXIV:743,860-777,615, 99.2% matches), is in all 4 configurations and the 1:1 filter keeps it: at most 26.4% of that ABA#0 region also aligns to chrX of the same partner (also_same_chrom1 0.000 to 0.264), so it looks like a rearrangement in ABA#0, not a repeat copy.

## impg failure: partition -o gfa with hapseeds_mm11
`impg partition -o gfa` exits 1 after 350 s on the hapseeds_mm11 PAF, in partition 304 (AIS#2#chrXV:789728-794738, 0-based, 5,010 bp: CCATCACCCC then 5,000 N).
impg builds each partition graph by aligning its sequences with FastGA, and FastGA's GIXmake aborts on this sequence (`malloc(): unsorted double linked list corrupted`, `FastGA: Call to GIXmake failed`).
The other 3 configurations put that region in a larger partition, so they pass.
The bug is a memory error in GIXmake: under valgrind, FastGA on a FASTA holding only `>c` and `CCATCACCCC` gives an invalid write of size 4 in GIXmake `distribute`, 0 bytes after a 36-byte block, and 2 invalid reads of size 8 in `distribute` (FastGA `Get_GDB_Paths` also reads 1 to 3 bytes before a block in `strcmp`).
On a 2,000 bp random sequence valgrind reports 0 GIXmake errors and 2 `Get_GDB_Paths` reads, and FastGA exits 0, so the GIXmake errors come with the 10 bp input.
Whether glibc then aborts depends on the heap layout: in one directory `impg graph` on that FASTA failed 5 of 5 times, in 3 other directories it passed.
Reproduction (lambda01, impg a38babd, files in repro-fastga/):
```
printf '>c\nCCATCACCCC\n' > c.fa
valgrind --trace-children=yes -q FastGA -1:o.1aln -P. -T1 c.fa c.fa   # FastGA, GIXmake from impg's target/release on PATH
impg graph --sequence-files c.fa -g c.gfa -t 4 --temp-dir $PWD     # exit 1 in repro-fastga/impg, 5 of 5 runs
samtools faidx yeast12.fa 'AIS#2#chrXV:789729-794738' > p304.fa; impg graph --sequence-files p304.fa -g p304.gfa -t 1   # exit 1, also with -t 4 and -t 32
```
We did not fix it in this first pass. The user approved the fix the same day (next section).

## GIXmake fix (user, 2026-12-11)
The bug, at FASTGA fork 634c555 (AndreaGuarracino/FASTGA, branch pangenome; upstream thegenemyers/FASTGA 178afcb has the same code): `distribute()` in GIXmake.c splits the k-mer first bytes into NPARTS parts (at least 8) at thresholds `t = n * total / NPARTS`.
With fewer k-mers than parts, `t` is 0, so every bucket passes `buck[i] >= t`: at i = 0 line 677 reads `buck[-1]`, and `n` grows past NPARTS so line 683 writes `Ksplit[n]` past the NPARTS+1 ints allocated at line 1919 (valgrind on the debug build: invalid read of size 8 at GIXmake.c:677, invalid write of size 4 at GIXmake.c:683, then a SIGSEGV in `k_sort`, GIXmake.c:1325).
The fix stops splitting at NPARTS and takes 0 before bucket 0 (2 lines).
- FASTGA PR AndreaGuarracino/FASTGA#12, merged as 436bdeb. The fork runs no CI (no workflow runs, Actions never triggered), so we tested on lambda01 (Linux x86_64) only, no macOS: with the fix, valgrind reports no GIXmake error on the 10 bp input and FastGA exits 0; tiny inputs (1 to 60 bp and partition 304, at -T 1, 4, 32) fail 0 of 36 times (14 of 36 before); FastGA PAFs of yeast12 chrV are byte-identical before and after, with -f12 (3,664 records) and with -H (13,746 records).
- fastga-rs PR pangenome/fastga-rs#33 (submodule bump, test `sequence_shorter_than_a_kmer`: fails before, passes after on lambda01), CI green on ubuntu and macOS, merged as e5dcf02.
- sweepga PR pangenome/sweepga#69 (fastga-rs pin, no test), CI green on ubuntu and macOS, merged as b2ebf62.
- impg PR pangenome/impg#405 (sweepga and fastga-rs pins, test `graph_of_a_sequence_shorter_than_a_kmer`: fails before on lambda01 with "GIXmake: Failed read of GDB sequence file", passes after), CI green on ubuntu, ubuntu arm and macOS, merged as 23bb688.
- Re-run with impg 23bb688 (`07-rerun.sh`): the default and hapseeds_mm11 PAFs are byte-identical to the a38babd ones (md5 bffd4bcf and 135977ca). `impg partition -o gfa` on hapseeds_mm11 now exits 0 (307 s, 14.5 GB), 364 partition graphs, partition304.gfa holds the path AIS#2#chrXV:789728-794738; lace exits 0; all 301 laced paths spell their input (0 differ), 9 of 310 sequences (52,050 bp) have no path (7 sequences, 37,787 bp, with the default).
- Not fixed, other valgrind reports: FastGA `Get_GDB_Paths` (GDB.c:240) reads 1 to 3 bytes before a string in `strcmp`, on both inputs we ran under valgrind (10 bp and 2,000 bp); GIXmake `compress_thread` (GIXmake.c:1233, 1262) reads an uninitialised byte when a part holds no k-mer.

## Middle way between the default and haplotype seeds
What the options do (sweepga 6b0125f): `--fastga-frequency N` passes FastGA `-f N`; without it, `-f` = haplotypes x `--fastga-frequency-multiplier` (at least 10), so 12 for yeast12; with `--fastga-haplotype-seeds` FastGA `-H` counts seeds per target haplotype and `-f` defaults to 10 per haplotype; `--batch-bytes` splits the FASTA into batches of sequences and aligns every pair of batches in a separate FastGA run with the same `-f`.
`05-candidates.sh` runs each candidate as `01-run.sh` (align, paf_stats.py, index, depth) and the chrV graph from the PAF cut to chrV; `08-cand-timing.sh` repeats the alignment of the closest candidates 3 times in rotated order (all PAFs identical to the first run).

Result: raising the total frequency cutoff barely moves S. kudriavzevii coverage, because FastGA still chooses its seeds over all 12 haplotypes together: S288C bp covered by each S. kudriavzevii haplotype 1,839,865-1,988,115 (`-f24` + 1:1) and 1,960,911-2,152,003 (`-f200` + 1:1), vs 1,207,376-1,361,893 (default) and 10,127,947-10,149,815 (hapseeds_mm11).
Batches help unevenly: with `--batch-bytes 25M` the 3 S. kudriavzevii haplotypes cover 2,061,260 to 10,043,099 bp, depending on their batch.
The middle way is haplotype seeds with a lower per-haplotype frequency: `-H -f2` + 1:1 (hapf2_mm11) covers 10,094,380-10,117,202 bp (99.7% of hapseeds_mm11), with S. kudriavzevii depth 2.49 vs 2.50 of 3, same-chromosome fractions 0.9956 / 0.9982 / 0.9994 vs 0.9953 / 0.9981 / 0.9994, off-chromosome 621 records / 3,039,613 bp vs 624 / 3,277,350, chrV shared by all 12 28.1% vs 28.3%, at a median 992 vs 1,595 CPU s, 2.3 vs 3.4 GB peak RSS and 74 vs 121 s wall (3 replicates each; default 247 CPU s, 1.2 GB, 32 s).
`-H -f1` gives an empty PAF (FastGA writes 0 records) and impg align exits 0 anyway; impg depth then exits 1.

## hapf2_mm11 as the impg default (user, 2026-12-11)
The user approved hapf2_mm11 (`-H -f2` + 1:1) as the impg FastGA default, on the condition that at 96 haplotypes it costs at most 4 times the default.
`06-scaling.sh` aligns nested subsets of scrap135-outgroups.fa (the 12 yeast12 haplotypes plus the first N-12 of the other 164 in a fixed random order) on CPUs 96-127, and `scaling_fit.py` fits cost = a * N^b on log-log (N = 12: median of 3 runs on yeast12 from `cand_timing.tsv`; N = 24, 48, 96: 1 run each), then predicts N = 176.
At N = 96, hapf2_mm11 took 46,597 CPU s (user + sys) and the default 17,522, so 2.66 times (user alone: 44,235 vs 12,013 s, 3.68 times); wall 4,142 vs 1,488 s; peak RSS 27.6 vs 12.3 GB.
The host was shared (1-minute load average 134 to 285 at the starts), so wall and sys time carry noise: the default at 96 spent 5,508 s in sys, 31% of its CPU.

| config | cost | N=12 | N=24 | N=48 | N=96 | exponent b | R^2 (log-log) | predicted N=176 |
|---|---|---|---|---|---|---|---|---|
| default | wall s | 31.7 | 101.7 | 347.5 | 1,488.3 | 1.84 | 0.997 | 4,200 |
| default | CPU s | 246.8 | 924.5 | 3,553.9 | 17,521.5 | 2.04 | 0.998 | 55,677 |
| default | peak RSS GB | 1.2 | 3.2 | 7.0 | 12.3 | 1.12 | 0.987 | 26.9 |
| hapf2_mm11 | wall s | 74.4 | 294.0 | 968.0 | 4,142.0 | 1.91 | 0.999 | 12,652 |
| hapf2_mm11 | CPU s | 992.3 | 3,413.7 | 10,771.1 | 46,597.4 | 1.83 | 0.997 | 130,902 |
| hapf2_mm11 | peak RSS GB | 2.3 | 6.0 | 14.5 | 27.6 | 1.21 | 0.992 | 62.8 |

hapseeds_mm11 (`-H -f10` + 1:1) is incomplete in `results/scaling.tsv`: N = 24 ran (7,247 CPU s, 8.1 GB), and we stopped the run at N = 48 after 2,281 s (user, 2026-12-11), so that row reads `stopped`, and we did not fit it.
For the 176 haplotypes of scrap135-outgroups, the fit predicts 3.5 h wall at 32 threads, 36 CPU hours and 63 GB peak RSS with hapf2_mm11 (default: 1.2 h, 15 CPU hours, 27 GB); 176 is 1.8 times the largest N we ran.

impg PRs:
- pangenome/impg#408: `--fastga-frequency` below 2 with haplotype seeds is an error (FastGA `-H -f1` keeps no seed and wrote an empty PAF with exit 0). Test `align_haplotype_seeds_frequency_1_is_an_error`. CI green on ubuntu, ubuntu arm and macOS, merged as 7cd215b.
- pangenome/impg#413: with `--aligner fastga`, impg uses haplotype seeds at `--fastga-frequency 2` unless given, and `--num-mappings auto` (the new default) resolves to 1:1 with FastGA and many:many with wfmash. `--fastga-global-seeds --num-mappings many:many` gives the old behaviour. AlnOpts is shared, so the change also applies to `impg graph`, `query`/`partition -o gfa` and the library defaults. Crush bubble realignment (resolution.rs) keeps global seeds and its own per-bubble k-mer frequency, as before. `--format joblist` now writes `-H` (and the file once for a self pair, as fastga-rs does), which it dropped before. Test `align_fastga_defaults_to_haplotype_seeds`, and `align_joblist_frequency_counts_haplotypes` now passes `--fastga-global-seeds`. CI green on ubuntu, ubuntu arm and macOS, merged as 6546e0a.

`09-newdefault.sh` checks the new default on yeast12 (CPUs 32-63, so its times are not comparable with the tables): with impg 35adb30 (the #413 head) and again with main 6546e0a, `impg align` with no seed flags gives `-H -f2` and 1:1, and a PAF byte-identical to hapf2_mm11 (md5 41444f7b, 110,904 records); `--fastga-global-seeds --num-mappings many:many` gives `-f12`, many:many and a PAF byte-identical to the old default (md5 bffd4bcf, 43,902 records).

Not fixed, found by the joblist check: FastGA (fork 436bdeb) writing PAF to stdout exits 1 with "Cannot write overlap gather file" at -T32 on yeast12, with the old joblist line (`FastGA -f12 -T32 -l0 yeast12.fa yeast12.fa`) as well as the new one (`FastGA -f2 -H -T32 -l0 yeast12.fa`), and on chrV with `-f2 -H -T32 chrV.fa`. The new line also exits 1 at -T1 on yeast12 (`09-newdefault.sh`, which then stops; its log lines are in `results/newdefault.txt`). On chrV the lines pass at -T1 (`-f2 -H` gives 9,263 records), and with `-1:out.1aln`, the output impg uses, FastGA exits 0 on yeast12 (`-f12`) and on chrV (`-f2 -H`). Raising the open-file limit from 1,024 to 8,192 does not help. So `impg align --format joblist` on yeast12 gives FastGA lines that fail, with the old default as with the new one.

## Tables

The candidate tables, with the Pareto front of coverage against CPU, are in `results/cand_tables.md`.

### Cost of every step (pinned CPUs 96-127)

| config | step | exit | wall s | CPU s (user+sys) | peak RSS GB | load avg 1 min | pinned CPUs busy % before |
|---|---|---|---|---|---|---|---|
| default | align | 0 | 18.7 | 172.7 | 1.21 | 49.54 | 12.1 |
| default | index | 0 | 0.3 | 4.9 | 0.04 | 75.06 | 1.9 |
| default | depth | 0 | 0.0 | 0.1 | 0.02 | 73.61 | 0.7 |
| default | partition.gfa | 0 | 269.1 | 7502.4 | 14.70 | 73.61 | 3.6 |
| default | lace | 0 | 35.1 | 47.9 | 0.98 | 251.55 | 97.1 |
| default | check | 0 | 32.0 | 32.0 | 1.26 | 197.83 | 97.3 |
| default | chrV.graph | 0 | 252.6 | 412.3 | 1.42 | 180.65 | 99.0 |
| default | chrV.paf | 0 | 170.9 | 305.7 | 1.56 | 156.29 | 97.2 |
| mm11 | align | 0 | 28.0 | 200.4 | 1.21 | 111.60 | 55.5 |
| mm11 | index | 0 | 0.6 | 5.6 | 0.05 | 118.13 | 82.0 |
| mm11 | depth | 0 | 0.0 | 0.0 | 0.02 | 118.13 | 66.1 |
| mm11 | partition.gfa | 0 | 353.9 | 8756.6 | 14.47 | 116.59 | 60.1 |
| mm11 | lace | 0 | 45.8 | 64.9 | 0.96 | 253.49 | 86.7 |
| mm11 | check | 0 | 41.7 | 41.6 | 1.26 | 204.86 | 96.7 |
| mm11 | chrV.graph | 0 | 256.9 | 421.5 | 1.38 | 210.75 | 91.7 |
| mm11 | chrV.paf | 0 | 156.1 | 306.6 | 1.54 | 178.35 | 95.4 |
| hapseeds | align | 0 | 114.3 | 1615.1 | 3.44 | 143.52 | 78.6 |
| hapseeds | index | 0 | 1.5 | 17.2 | 0.10 | 137.87 | 96.1 |
| hapseeds | depth | 0 | 0.4 | 0.4 | 0.09 | 140.76 | 93.5 |
| hapseeds | partition.gfa | 0 | 422.7 | 8364.1 | 15.36 | 141.74 | 95.0 |
| hapseeds | lace | 0 | 39.7 | 60.1 | 0.99 | 182.20 | 98.4 |
| hapseeds | check | 0 | 30.5 | 30.5 | 1.22 | 178.14 | 95.7 |
| hapseeds | chrV.graph | 0 | 264.8 | 475.1 | 1.26 | 159.16 | 91.6 |
| hapseeds | chrV.paf | 0 | 318.5 | 500.3 | 1.35 | 152.56 | 55.6 |
| hapseeds_mm11 | align | 0 | 123.4 | 1549.0 | 3.43 | 156.09 | 95.2 |
| hapseeds_mm11 | index | 0 | 1.0 | 12.3 | 0.07 | 162.49 | 51.1 |
| hapseeds_mm11 | depth | 0 | 0.1 | 0.1 | 0.04 | 156.28 | 53.2 |
| hapseeds_mm11 | partition.gfa | 1 | 350.5 | 8529.6 | 11.35 | 156.28 | 50.7 |
| hapseeds_mm11 | lace | not run |  |  |  |  |  |
| hapseeds_mm11 | check | not run |  |  |  |  |  |
| hapseeds_mm11 | chrV.graph | 0 | 301.0 | 497.0 | 1.38 | 120.67 | 97.3 |
| hapseeds_mm11 | chrV.paf | 0 | 280.3 | 440.6 | 1.40 | 163.95 | 96.3 |

### impg align, 3 replicates per configuration (median, min-max)

| config | runs | exit | wall s | CPU s | peak RSS GB | load avg 1 min | pinned CPUs busy % before |
|---|---|---|---|---|---|---|---|
| default | 3 | 0,0,0 | 35.2 (33.9-50.9) | 226.8 (202.1-266.7) | 1.2 (1.2-1.2) | 191.6 (142.4-197.8) | 90.3 (21.9-92.8) |
| mm11 | 3 | 0,0,0 | 44.0 (35.1-47.2) | 238.1 (208.8-272.6) | 1.2 (1.2-1.2) | 160.9 (153.2-202.8) | 88.6 (84.0-96.7) |
| hapseeds | 3 | 0,0,0 | 134.5 (118.5-136.1) | 1540.9 (1467.2-1645.4) | 3.4 (3.4-3.4) | 175.2 (159.6-190.9) | 97.1 (11.0-98.7) |
| hapseeds_mm11 | 3 | 0,0,0 | 127.7 (121.3-133.6) | 1502.4 (1375.1-1580.9) | 3.4 (3.4-3.4) | 178.0 (156.2-190.5) | 96.3 (80.9-99.7) |

### The 4 configurations

| config | align wall s / CPU s / peak RSS GB | PAF records | S288C bp covered by each S. kudriavzevii haplotype (min-max of 3) | fraction of aligned bp on the same chromosome cer-cer / cer-par / cer-kud | off-chromosome records >= 10 kb | depth on S288C: mean haplotypes per base cer / par / kud | partition: graphs, wall, peak RSS | lace: wall, peak RSS | laced paths equal to input | chrV % S288C bp shared by all 12: impg graph / graph from cut PAF |
|---|---|---|---|---|---|---|---|---|---|---|
| default | 19 / 173 / 1.21 | 43902 | 1,207,376-1,361,893 | 0.9871 / 0.9983 / 0.9954 | 293 | 6.52 / 1.76 / 0.31 | 452, 269 s, 14.7 GB | 35 s, 1.0 GB | 303 of 310 sequences (0 differ, 37,787 bp without path) | 11.6 / 11.4 |
| mm11 | 28 / 200 / 1.21 | 39066 | 1,203,501-1,358,839 | 0.9957 / 0.9993 / 1.0000 | 121 | 6.48 / 1.76 / 0.31 | 503, 354 s, 14.5 GB | 46 s, 1.0 GB | 300 of 310 sequences (0 differ, 57,377 bp without path) | 11.6 / 11.1 |
| hapseeds | 114 / 1615 / 3.44 | 233263 | 10,377,888-10,523,019 | 0.9081 / 0.9204 / 0.9534 | 351 | 6.79 / 1.89 / 2.57 | 278, 423 s, 15.4 GB | 40 s, 1.0 GB | 305 of 310 sequences (0 differ, 25,319 bp without path) | 28.0 / 28.4 |
| hapseeds_mm11 | 123 / 1549 / 3.43 | 117994 | 10,127,947-10,149,815 | 0.9953 / 0.9981 / 0.9994 | 131 | 6.56 / 1.81 / 2.50 | failed (exit 1) after 350 s | not run | not run | 28.3 / 28.3 |

### Aligned bp per species pair (both directions of each alignment counted)

| config | species pair | haplotype pairs | records | aligned bp | aligned bp on the same chromosome | fraction |
|---|---|---|---|---|---|---|
| default | cer-cer | 21 | 11923 | 473,195,831 | 467,088,710 | 0.9871 |
| default | cer-par | 14 | 13632 | 297,061,563 | 296,562,958 | 0.9983 |
| default | cer-kud | 21 | 9543 | 62,687,384 | 62,397,243 | 0.9954 |
| default | par-par | 1 | 1020 | 23,441,953 | 23,154,513 | 0.9877 |
| default | par-kud | 6 | 4143 | 30,106,330 | 30,063,632 | 0.9986 |
| default | kud-kud | 3 | 2014 | 71,648,767 | 70,006,239 | 0.9771 |
| mm11 | cer-cer | 21 | 10031 | 460,234,957 | 458,269,272 | 0.9957 |
| mm11 | cer-par | 14 | 13368 | 296,197,025 | 295,987,933 | 0.9993 |
| mm11 | cer-kud | 21 | 9302 | 61,613,150 | 61,612,050 | 1.0000 |
| mm11 | par-par | 1 | 795 | 22,897,105 | 22,897,105 | 1.0000 |
| mm11 | par-kud | 6 | 4004 | 29,912,261 | 29,912,261 | 1.0000 |
| mm11 | kud-kud | 3 | 1354 | 69,670,108 | 69,572,839 | 0.9986 |
| hapseeds | cer-cer | 21 | 44062 | 541,533,062 | 491,741,570 | 0.9081 |
| hapseeds | cer-par | 14 | 43540 | 340,505,584 | 313,412,042 | 0.9204 |
| hapseeds | cer-kud | 21 | 95563 | 463,690,036 | 442,093,170 | 0.9534 |
| hapseeds | par-par | 1 | 3730 | 25,645,619 | 23,732,119 | 0.9254 |
| hapseeds | par-kud | 6 | 25169 | 134,840,982 | 127,874,990 | 0.9483 |
| hapseeds | kud-kud | 3 | 8293 | 76,491,868 | 70,519,920 | 0.9219 |
| hapseeds_mm11 | cer-cer | 21 | 12674 | 470,480,397 | 468,275,444 | 0.9953 |
| hapseeds_mm11 | cer-par | 14 | 18016 | 308,345,699 | 307,754,537 | 0.9981 |
| hapseeds_mm11 | cer-kud | 21 | 65038 | 430,255,437 | 429,986,166 | 0.9994 |
| hapseeds_mm11 | par-par | 1 | 1179 | 23,196,065 | 23,193,027 | 0.9999 |
| hapseeds_mm11 | par-kud | 6 | 16429 | 125,802,268 | 125,686,100 | 0.9991 |
| hapseeds_mm11 | kud-kud | 3 | 1639 | 69,729,520 | 69,636,762 | 0.9987 |

### Off-chromosome records between haplotypes, by aligned bp of the record (records / aligned bp)

| record length | default | mm11 | hapseeds | hapseeds_mm11 |
|---|---|---|---|---|
| <1kb | 307 / 181,961 | 5 / 2,555 | 50,460 / 19,239,539 | 129 / 52,847 |
| 1-5kb | 987 / 2,524,676 | 37 / 118,529 | 28,430 / 55,722,027 | 308 / 778,274 |
| 5-10kb | 307 / 2,028,621 | 44 / 326,376 | 5,532 / 33,380,684 | 56 / 399,542 |
| >=10kb | 293 / 4,133,275 | 121 / 1,825,686 | 351 / 4,991,090 | 131 / 2,046,687 |
| total | 1,894 / 8,868,533 | 207 / 2,273,146 | 84,773 / 113,333,340 | 624 / 3,277,350 |

### bp of each S. cerevisiae haplotype covered by alignments with each S. paradoxus and S. kudriavzevii haplotype (fraction of aligned bp on the same chromosome)

| S. cerevisiae | partner | default | mm11 | hapseeds | hapseeds_mm11 |
|---|---|---|---|---|---|
| ABA#0 | CBS432#0 | 10,853,612 (0.9934) | 10,759,761 (0.9987) | 11,576,965 (0.8643) | 11,086,149 (0.9968) |
| ABA#0 | YPS138#0 | 10,703,606 (0.9936) | 10,613,036 (0.9988) | 11,363,909 (0.9212) | 10,980,992 (0.9986) |
| ABA#0 | CR85#0 | 1,188,632 (0.9961) | 1,175,737 (1.0000) | 10,477,902 (0.9503) | 10,124,191 (0.9987) |
| ABA#0 | IFO1802#0 | 1,277,583 (1.0000) | 1,275,420 (1.0000) | 10,588,738 (0.9279) | 10,168,992 (0.9988) |
| ABA#0 | ZP591#0 | 1,214,180 (0.9954) | 1,200,230 (1.0000) | 10,433,950 (0.9505) | 10,121,476 (0.9986) |
| AIC#0 | CBS432#0 | 10,714,094 (0.9990) | 10,709,306 (0.9990) | 11,314,461 (0.9110) | 11,012,240 (0.9981) |
| AIC#0 | YPS138#0 | 10,624,925 (0.9990) | 10,617,845 (0.9990) | 11,207,426 (0.9429) | 10,948,584 (0.9979) |
| AIC#0 | CR85#0 | 1,205,721 (1.0000) | 1,205,721 (1.0000) | 10,284,951 (0.9672) | 10,089,736 (0.9990) |
| AIC#0 | IFO1802#0 | 1,291,179 (1.0000) | 1,291,179 (1.0000) | 10,355,690 (0.9514) | 10,088,640 (0.9990) |
| AIC#0 | ZP591#0 | 1,210,067 (1.0000) | 1,210,067 (1.0000) | 10,279,389 (0.9675) | 10,109,264 (0.9993) |
| AIS#1 | CBS432#0 | 10,647,870 (0.9986) | 10,643,720 (0.9990) | 11,262,892 (0.9025) | 10,931,479 (0.9979) |
| AIS#1 | YPS138#0 | 10,603,198 (0.9974) | 10,590,405 (0.9978) | 11,191,462 (0.9303) | 10,915,145 (0.9974) |
| AIS#1 | CR85#0 | 1,686,288 (0.9908) | 1,643,562 (1.0000) | 10,553,012 (0.9505) | 10,045,999 (0.9992) |
| AIS#1 | IFO1802#0 | 1,664,413 (0.9944) | 1,648,188 (1.0000) | 10,661,442 (0.9339) | 10,106,376 (0.9990) |
| AIS#1 | ZP591#0 | 1,669,544 (0.9853) | 1,637,029 (1.0000) | 10,532,857 (0.9556) | 10,078,953 (0.9993) |
| AIS#2 | CBS432#0 | 9,303,604 (1.0000) | 9,295,792 (1.0000) | 10,545,791 (0.9034) | 10,305,675 (0.9982) |
| AIS#2 | YPS138#0 | 9,131,081 (0.9999) | 9,129,349 (1.0000) | 10,480,711 (0.9363) | 10,255,863 (0.9985) |
| AIS#2 | CR85#0 | 2,453,217 (0.9843) | 2,419,584 (1.0000) | 10,292,225 (0.9451) | 9,764,663 (1.0000) |
| AIS#2 | IFO1802#0 | 2,617,660 (0.9928) | 2,503,449 (1.0000) | 10,382,269 (0.9258) | 9,807,907 (1.0000) |
| AIS#2 | ZP591#0 | 2,451,156 (0.9899) | 2,428,420 (1.0000) | 10,284,947 (0.9480) | 9,779,040 (0.9999) |
| CIH#1 | CBS432#0 | 10,764,335 (0.9981) | 10,721,862 (0.9990) | 11,334,293 (0.9299) | 11,031,090 (0.9988) |
| CIH#1 | YPS138#0 | 10,613,205 (0.9991) | 10,583,797 (0.9991) | 11,087,053 (0.9568) | 10,889,687 (0.9985) |
| CIH#1 | CR85#0 | 1,198,413 (1.0000) | 1,195,360 (1.0000) | 10,276,127 (0.9655) | 10,077,399 (0.9995) |
| CIH#1 | IFO1802#0 | 1,246,247 (1.0000) | 1,244,084 (1.0000) | 10,345,883 (0.9531) | 10,082,982 (0.9996) |
| CIH#1 | ZP591#0 | 1,212,029 (1.0000) | 1,209,866 (1.0000) | 10,278,065 (0.9657) | 10,087,507 (0.9994) |
| CIH#2 | CBS432#0 | 10,579,481 (0.9992) | 10,564,073 (1.0000) | 11,056,700 (0.9558) | 10,891,818 (0.9977) |
| CIH#2 | YPS138#0 | 10,452,762 (1.0000) | 10,443,907 (1.0000) | 10,896,691 (0.9653) | 10,782,314 (0.9973) |
| CIH#2 | CR85#0 | 1,157,215 (1.0000) | 1,153,537 (1.0000) | 10,089,442 (0.9721) | 9,929,400 (0.9996) |
| CIH#2 | IFO1802#0 | 1,177,968 (1.0000) | 1,175,588 (1.0000) | 10,124,767 (0.9659) | 9,953,084 (0.9994) |
| CIH#2 | ZP591#0 | 1,159,535 (1.0000) | 1,156,747 (1.0000) | 10,113,971 (0.9720) | 9,969,433 (0.9995) |
| S288C#0 | CBS432#0 | 10,837,351 (0.9999) | 10,810,429 (1.0000) | 11,668,130 (0.8529) | 11,130,525 (0.9980) |
| S288C#0 | YPS138#0 | 10,689,902 (1.0000) | 10,671,055 (1.0000) | 11,394,947 (0.9345) | 11,073,088 (0.9993) |
| S288C#0 | CR85#0 | 1,253,816 (1.0000) | 1,250,831 (1.0000) | 10,433,503 (0.9615) | 10,149,815 (0.9998) |
| S288C#0 | IFO1802#0 | 1,361,893 (1.0000) | 1,358,839 (1.0000) | 10,523,019 (0.9398) | 10,138,505 (0.9996) |
| S288C#0 | ZP591#0 | 1,207,376 (0.9995) | 1,203,501 (0.9995) | 10,377,888 (0.9609) | 10,127,947 (0.9998) |

### % of each S288C chromosome covered by alignments with CR85#0 / IFO1802#0 / ZP591#0

| chrom | bp | default | mm11 | hapseeds | hapseeds_mm11 |
|---|---|---|---|---|---|
| chrI | 219,929 | 16.4 / 11.6 / 16.4 | 16.4 / 11.6 / 16.4 | 67.0 / 67.0 / 67.1 | 64.2 / 65.0 / 64.5 |
| chrII | 813,597 | 15.4 / 16.0 / 15.6 | 15.4 / 16.0 / 15.6 | 88.6 / 90.5 / 90.1 | 86.8 / 87.4 / 88.1 |
| chrIII | 341,580 | 10.7 / 9.7 / 10.7 | 10.7 / 9.7 / 10.7 | 75.4 / 76.5 / 74.1 | 70.5 / 70.5 / 69.2 |
| chrIV | 1,566,853 | 5.8 / 7.0 / 6.5 | 5.8 / 7.0 / 6.5 | 86.0 / 87.0 / 86.2 | 83.2 / 83.1 / 83.4 |
| chrV | 583,092 | 10.9 / 12.2 / 10.9 | 10.9 / 12.2 / 10.9 | 81.0 / 84.5 / 81.2 | 78.7 / 79.4 / 79.0 |
| chrVI | 271,539 | 2.8 / 2.8 / 2.8 | 2.8 / 2.8 / 2.8 | 71.7 / 77.1 / 72.7 | 68.9 / 72.3 / 71.1 |
| chrVII | 1,091,538 | 9.8 / 11.7 / 10.0 | 9.8 / 11.7 / 10.0 | 86.5 / 87.7 / 86.9 | 84.7 / 85.8 / 85.5 |
| chrVIII | 581,049 | 8.0 / 9.5 / 8.3 | 8.0 / 9.5 / 8.3 | 84.3 / 85.0 / 82.6 | 78.5 / 78.9 / 78.2 |
| chrIX | 440,036 | 14.9 / 11.4 / 9.3 | 14.9 / 11.4 / 9.3 | 84.5 / 85.4 / 83.5 | 79.8 / 80.7 / 80.4 |
| chrX | 751,611 | 8.6 / 10.0 / 8.6 | 8.6 / 10.0 / 8.6 | 86.2 / 86.4 / 86.6 | 83.8 / 83.1 / 84.2 |
| chrXI | 666,862 | 5.4 / 6.9 / 5.4 | 5.4 / 6.9 / 5.4 | 87.2 / 88.6 / 88.5 | 86.7 / 88.0 / 88.0 |
| chrXII | 1,075,542 | 11.7 / 14.3 / 11.8 | 11.7 / 14.3 / 11.8 | 84.9 / 85.6 / 84.1 | 83.2 / 82.7 / 83.0 |
| chrXIII | 930,506 | 13.4 / 14.2 / 11.9 | 13.4 / 14.2 / 11.9 | 88.9 / 90.2 / 88.2 | 86.6 / 87.3 / 86.3 |
| chrXIV | 777,615 | 11.1 / 11.2 / 10.8 | 10.7 / 10.8 / 10.3 | 90.0 / 89.9 / 90.1 | 88.5 / 88.9 / 88.7 |
| chrXV | 1,091,343 | 10.7 / 15.1 / 12.0 | 10.7 / 15.1 / 12.0 | 85.4 / 86.3 / 85.7 | 84.1 / 84.7 / 84.6 |
| chrXVI | 954,457 | 8.8 / 9.6 / 8.8 | 8.8 / 9.6 / 8.8 | 85.9 / 88.6 / 86.3 | 84.0 / 84.1 / 84.1 |
| chrMT | 85,793 | 44.3 / 0.0 / 0.0 | 44.3 / 0.0 / 0.0 | 77.1 / 0.0 / 0.0 | 72.6 / 0.0 / 0.0 |


## Synteny-aware 1:1 on chains in sweepga (user, 2026-12-12)
The problem: the 1:1 filter keeps, at each position, only the best-scoring alignment, so a long paralog can push out the true homolog. Example: on MAL1, S288C chrVII:1,076,380-1,082,123 aligns to AIC chrVII:1,056,771-1,062,520 (5,758 bp, 1.8% divergence), but on AIC chrVII that stretch lies inside the alignment with S288C chrII:800,927-812,602 (11,717 bp, 2.8% divergence), which scores higher (identity times log of length) and wins; the AIC chrVII copy is dropped in both directions.

Principle, written before any scoring: the true homolog keeps the order of its neighbours, so 1:1 compares collinear chains, not single alignments.
- A chain is a run of alignments between the same two sequences, on the same strand, in increasing order on both sequences, with gaps up to 50 kb on each (sweepga scaffold-jump 50000), kept only if it covers at least 10 kb (scaffold-mass 10000). Both thresholds are sweepga's existing defaults, applied as they are, with no new threshold.
- Chains compete 1:1 across all chromosomes of each pair of genomes, and every member of the winning chain is kept.
- Where no chain covers a stretch, today's per-alignment 1:1 applies.
- impg keeps its default 1:1 until we have measured this; we do not switch to many:many.
- The SYNG synteny Rule 2 uses the same definition.

Measures, against today's 1:1, many:many and the old paper PAF on yeast12: MAL1 orthologs, depth-0 bp and refine support; ENA, CUP1, ACT1 and ASP3; chrV sharing and S. kudriavzevii bp from non-syntenic chromosomes; Fig. 5a means; PAF records, time and peak RSS. Holdouts, never tuned on: introgression on the confirmed truth and genotype refine SYNG against PAF.

Step 1, checked with sweepga 59ecb30 on lambda01 (unfiltered FastGA `-H -f2` PAF of yeast12, 202,946 records):
- `sweepga --num-mappings 1:1` gives 110,904 records (10.8 s, 173 MB), and the first 12 columns are identical to the impg default PAF (md5 of sorted columns b6150a77).
- Removing only the 2 S288C chrII to AIC chrVII records (one per direction) and re-running 1:1 keeps the AIC chrVII copy in both directions, so that chrII alignment alone removes it. The AIC chrX alignment overlaps the copy by 702 bp (12%) on S288C and is not the cause.
- Existing options do not do this: `--num-mappings many:many --scaffold-filter 1:1` keeps the AIC chrVII and CIH#1 copies but gives 130,321 records and also keeps AIC chrII:787,372-793,118 for the same S288C stretch, because the scaffold 1:1 sweep compares chains only within one pair of chromosomes (sweepga src/plane_sweep_scaffold.rs, apply_one_to_one_sweep).

Step 2, sweepga branch feat/chain-one-to-one (8ecc59f): the principle left open what happens when a winning chain is best on only part of its span (the sweep keeps a record that is best at any position). We chose the rule after looking at MAL1 and at the AIS#1 chrVII copy, so it is tuned on them and is not a holdout result: a member of a winning chain is dropped only where higher-scoring winning chains cover all of its span on one axis, and a record outside the winning chains (kept by the per-mapping 1:1) only where any winning chain covers all of its span on one axis. Two rules we tried first and dropped: dropping on any overlap lost the AIS#1 chrVII copy (S288C chrVII:1,076,380-1,082,123 to AIS#1 chrVII:1,068,253-1,073,995), whose chain overlaps the larger chrVII chain by 1 bp; keeping all members of a winning chain kept ABA chrII copies next to the ABA chrVII copy.

Step 2b, no reuse of one stretch inside a chain (user, 2026-12-12), written before any scoring: a chain is a collinear series, so two of its members must not cover the same stretch on either sequence. sweepga's chaining (merge_mappings_into_chains, used by today's scaffold step and by the chain 1:1) accepts an overlap of up to scaffold-jump/5 = 10 kb between neighbours on each sequence, so tandem copies on one side chain onto a single copy on the other: on AIS, three AIS#1 ASP3 units (AIS#1 chrXII 504,812-513,536, 513,890-522,614, 522,967-531,688) form one chain with the same ZP591 unit (ZP591 chrXII 446,815-455,545), and rule (c) then calls 31,200 bp of the array S. kudriavzevii. The change allows neighbours to overlap by at most 40 bp on each sequence, FastGA's default k-mer length (GIXmake -k40): two local alignments that meet can share one seed at their boundary, as at S288C chrVII:1,076,380-1,076,381 (1 bp) between the AIS#1 chrVII chain and its next copy. The 40 bp comes from FastGA, not from scoring. We measure today's 1:1 and the chain 1:1, each with and without the change, on the same holdouts.

## gfa2vcf fixes in povu and the liteseq pin (user, 2026-12-12)
povu PR pangenome/povu#36 (base fast-native-flubble-decomposition, the revision impg pins) fixes three native VCF failures on impg region graphs: mixed-type sites (written as vg deconstruct writes them, anchored on the last base of the start node), repeated bubbles (IDs `_2`, `_3` in path order) and their genotypes (each pass from its own sample stretch). With all three, impg gfa2vcf writes a VCF for 65 of 65 yeast12nd region graphs (13 of 65 before).
povu CI broke on the ubuntu-26.04 runner (GCC 11.5.0, glibc 2.43) at liteseq gfa.c:92 (-Werror=discarded-qualifiers), on the base revision as well. We opened the const fix upstream as urbanslug/liteseq#1 (head 7973985, left open) and, as the user decided ("use our fork if needed"), point povu's cmake/deps.cmake at AndreaGuarracino/liteseq 7973985 in #36. When urbanslug merges #1, povu goes back to urbanslug/liteseq at the merge commit.

### Four 1:1 filters on the holdouts, and the decision (user, 2026-12-12)
today = sweepga 59ecb30 (impg's FastGA default); ban = e8d374c (today plus chain neighbours overlapping by at most 40 bp); chain = 8ecc59f (1:1 on chains); chain+ban = 76cf892. Introgression calls use rule (c), nearest species, in every row (agent scripts in lambda01:$ROOT/ci-tmp/introgression-ctl/scripts: 67-filters.sh, 68-filters-ban.sh, 62-ladder.sh, 33-runscore.py, 58-ais-score.py, 66-ais-paf.sh); refine is genotype-genes/18-refine-holdout.sh (impg 6ac82b0) against the SYNG refine; false end bp are within 30 kb of a contig end.

| measure | today | ban | chain | chain+ban |
|---|---|---|---|---|
| 173 confirmed D'Angiolo: found | 173/173 | 173/173 | 173/173 | 173/173 |
| 173: bp recall | 0.9721 | 0.9721 | 0.9721 | 0.9721 |
| 173: false interior / end bp | 495,004 / 471,415 | 503,004 / 454,515 | 539,251 / 556,969 | 518,551 / 596,267 |
| AIS, 23-haplotype panel: found, recall | 3/3, 0.9628 | 3/3, 0.9628 | 3/3, 0.9714 | 3/3, 0.9641 |
| AIS-23: false interior / end bp | 168,500 / 40,298 | 169,100 / 43,598 | 241,000 / 67,500 | 199,900 / 82,750 |
| AIS-23: call bp in the ASP3 array (AIS#1 chrXII:441,364-723,067) | 54,600 | 54,600 | 74,000 | 72,300 |
| AIS, yeast12: found, recall | 3/3, 0.9631 | 3/3, 0.9631 | 3/3, 0.9711 | 3/3, 0.9683 |
| AIS-y12: false interior / end bp | 97,562 / 27,276 | 97,962 / 28,676 | 126,262 / 65,026 | 103,862 / 76,226 |
| AIS-y12: false bp in the ASP3 array | 5,500 | 5,500 | 36,700 | 5,500 |
| refine vs SYNG, all 1,053 regions: differing | 322 | 324 | 317 | 349 |
| refine vs SYNG, complex 111: differing | 60 | 60 | 56 | 61 |
| MAL1 partners of S288C chrVII:1,076,380-1,082,123 (> 3 kb) | ABA chrVII x2, AIC chrX, AIS#1 chrVII | as today | ABA chrVII x2, AIC chrVII, AIS#1 chrVII x2, CIH#1 chrVII_8, S288C chrII | ABA chrII, ABA chrVII, AIC chrVII, AIS#1 chrVII x2, CIH#1 chrVII_8, S288C chrII |
| yeast12 PAF records | 110,904 | 109,676 | 114,768 | 111,536 |
| yeast12 off-chromosome records / bp | 621 / 3,039,613 | 570 / 2,918,494 | 664 / 2,500,554 | 718 / 2,502,127 |
| sweepga filter time / peak RSS (1 run, shared host) | 7.0 s / 173 MB | 8.7 s / 175 MB | 7.9 s / 228 MB | 9.5 s / 175 MB |

Decision (user, 2026-12-12): impg keeps today's 1:1 (sweepga 59ecb30). The branches feat/no-reuse-only, feat/chain-one-to-one and feat/chain-no-reuse stay pushed on pangenome/sweepga with no PR, and we stopped the yeast12ch pipeline run of the chain filter. Stated limit of today's 1:1: at MAL1, the AIC chrVII copy of S288C chrVII:1,076,380-1,082,123 is dropped because the longer S288C chrII paralog alignment covers it on AIC chrVII, and AIC keeps only the chrX paralog alignment there (also the AIS#1 second chrVII copy and the CIH#1 chrVII_8 copy are dropped).
Full sweepga test suite on lambda01 (`cargo test --release --no-fail-fast`): ban 278 pass, 2 fail (test_golden_paf_output, golden checksum changes with the output; test_performance_regression, 76.7 s against a 60 s limit on a loaded host, not run on 59ecb30 under the same load); chain+ban 279 pass, 2 fail (test_golden_paf_output; test_filter_idempotence, 1:1 on chains is not idempotent: a second pass over its own output keeps 15,162 of 15,180 mappings); the rerun on chain was stopped by the decision.

## yeast12nd figures: impg commits per step (2026-12-12)
The yeast12nd outputs come from several impg commits: align, index, 05, 07 and eval from e1aad21; 06 and 08 from 34be92a (MALLOC_ARENA_MAX=8); 05 and 06 again from 14b4840 (povu bf2630b, gfa2vcf on mixed sites), so steps.tsv holds rows of several commits and plot_figures keeps the last row of each step. These fig-new figures are previews, not paper figures: the paper figures will come from one yeast12nd rerun on one impg main commit after impg #427 and the NO_CALL fix land (coordinator, 2026-12-12).
Supp. Fig. S1 panel d (query time against region size, the HPRC comparison) is missing: the panel is a placeholder box ("Not in this run").
For that final rerun, 12-rerun-yeast12.sh (build step) makes timed() of the scripts-SHA7 copy write the impg commit as column 8 of every steps.tsv and scripts.tsv row, and 15-figures.sh exits 1 unless every steps.tsv row carries the commit it was given; ALLOW_MIXED=1 draws previews from a mixed steps.tsv and must not be used for paper figures (coordinator, 2026-12-12). The old steps.tsv (847 rows without the column) is moved aside before that rerun.

## Cost of impg #426 (283d7fa) in genotype-infer (2026-12-12, kept by the user)
#426: a syncmer found at two places of one haplotype anchors neither, so copies elsewhere (a Ty element on another chromosome) stop being candidates.
Measured on yeast12nd sim 30X, same pack and GAF (2,415,764 read pairs), same 32 cores (lambda01 ci-tmp/hapseeds/scripts/speed.sh): 34be92a 155.57 s wall, a39d01a 17.72 s, a39d01a with 283d7fa reverted 161.05 s, so #426 alone explains the speedup (184.0 s against 25.9 s in the 08 runs of steps.tsv, 7.1x).
The cost: NO_CALL windows 104 → 187 of 761 (239,855 → 440,022 bp). Both-correct with the Fig. 4a rule (scorer /home/guarracino/git/impg-paper/experiments/yeast235/genotype_score.py, run by /home/guarracino/git/impg-paper/experiments/hapseeds/17-rescore-426.sh), over the 12,081,325 bp of the 673 windows where both true haplotypes have an interval, NO_CALL windows scored as no call: 0.5226 (34be92a, 6,313,211 bp) → 0.5397 (a39d01a, 6,520,623 bp, the Fig. 4a value).
