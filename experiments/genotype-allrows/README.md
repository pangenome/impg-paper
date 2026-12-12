# genotype-allrows

Problem: with `--partitions`, impg genotype-infer typed only the rows of a partition that lie on the sequence of its first row, and dropped every other row without a message.
Example: in the yeast12 partitions, 113 partitions start with an S288C#0 row and hold 735 S288C#0 rows, but impg main e2283cd made windows from only 289 of them; the other 446 S288C#0 rows lie on other S288C#0 chromosomes of the same partition and were never typed.
User approval of the fix: 2026-12-11.

impg change: pangenome/impg#409, branch fix/genotype-partition-allrows on main e2283cd, commit 9d4551c, merged 2026-12-11 19:36 MST as 775a3a8 after green CI on ubuntu-latest, ubuntu-24.04-arm and macos-latest.
The partition reader (`parse_bed_like` in src/commands/infer.rs) now keeps every row of the first row's haplotype (PanSN `sample#haplotype`; a name that is not PanSN is its own haplotype), merges rows within `-d` per sequence, and logs one line: partitions, haplotypes of the first rows, rows used, windows made, rows on other haplotypes not typed.
The rows on other haplotypes are the homologous copies of the reference rows; the genotyper reaches them through the panel, so they are not windows.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-allrows/`, cores 224-255.
Inputs are those of experiments/genotype-candidates: k=63 SYNG index, packs and GAFs of experiments/syncmer-k, partitions `analysis/yeast12/genotype/partitions.ref-first.bed` (5,197 rows, 124 partitions), the defaults of the build (span 0.3, anchor ratio 0.02), no `-d`.
Before = impg main e2283cd, after = 9d4551c (the same commit plus the PR).

## Scripts

| Script | What it does |
|---|---|
| `01-build.sh COMMIT [TEST]` | Builds impg at a commit; TEST=1 also runs the PR's unit test |
| `02-infer.sh TAG IMPG THREADS` | genotype-infer on the 9 samples, score A (genotype_score.py) |
| `03-compare.py BED BEFORE AFTER OUT` | Both readers re-implemented on the BED, checked against the calls of both runs; bp typed, score A on all, old and new windows |

## Results (2026-12-11 MST)

Partition reader (`results/compare.reader.tsv`):

| First row on | Partitions | Rows | Rows used before | Rows used after | Same haplotype, other sequence | Other haplotypes | Windows before | Windows after |
|---|---|---|---|---|---|---|---|---|
| S288C#0 | 113 | 5,159 | 289 | 735 | 446 | 4,424 | 289 | 735 |
| AIS#1, AIS#2, CIH#1 | 11 | 38 | 17 | 27 | 10 | 11 | 16 | 26 |

The windows of both runs match the re-implemented readers in all 9 samples. Old windows are a subset of the new ones, and no two new windows overlap.
S288C#0 nuclear bp (chrMT left out): 12,157,149 in the partitions, 10,710,785 typed before, 12,157,149 after.
The 11 partitions whose first row is not S288C#0 (AIS#2 7, AIS#1 2, CIH#1 2) have no S288C#0 row: they are AIS- or CIH-specific sequence, 38 rows. None of their rows overlaps a row of another partition, so these regions are typed nowhere else; they are typed on the AIS or CIH coordinates of their first row. Before the fix 21 of their 38 rows were not typed (10 on other sequences of the first row's haplotype, 11 on the other haplotype of the same strain, e.g. AIS#2 rows in a partition that starts on AIS#1); after the fix the 11 remain untyped.

Score A = fraction of scored window bp with both haplotypes right (genotype_score.py). New windows = windows typed after and not before.

| Sample | Attempted bp before | after | Scored bp before | after | A before | A after | A old windows after | A new windows | New windows in mosaic |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 | 11,009,044 | 12,544,289 | 10,576,561 | 11,825,627 | 0.5531 | 0.5314 | 0.5531 | 0.3476 | 342 |
| sim.5 | 11,009,044 | 12,544,289 | 10,576,561 | 11,828,973 | 0.5248 | 0.5031 | 0.5248 | 0.3201 | 363 |
| sim.10 | 11,009,044 | 12,544,289 | 10,576,561 | 11,829,324 | 0.5900 | 0.5665 | 0.5900 | 0.3679 | 366 |
| sim.30 | 11,009,044 | 12,544,289 | 10,622,159 | 11,875,234 | 0.5550 | 0.5299 | 0.5550 | 0.3174 | 368 |
| sra.AIS | 11,009,044 | 12,544,289 | 10,630,821 | 11,879,607 | 0.8173 | 0.7803 | 0.8173 | 0.4651 | 378 |
| pos.AIS.10 | 11,009,044 | 12,544,289 | 10,630,821 | 11,832,099 | 0.8987 | 0.8614 | 0.8987 | 0.5311 | 349 |
| pos.AIS.30 | 11,009,044 | 12,544,289 | 10,630,821 | 11,832,402 | 0.9045 | 0.8711 | 0.9045 | 0.5752 | 350 |
| pos.S288C.10 | 11,009,044 | 12,544,289 | 10,710,744 | 12,155,862 | 0.9979 | 0.9402 | 0.9979 | 0.5127 | 395 |
| pos.S288C.30 | 11,009,044 | 12,544,289 | 10,710,744 | 12,155,862 | 0.9979 | 0.9413 | 0.9979 | 0.5221 | 395 |

On the old windows the status of every window is the same before and after; only phase labels swap (2 to 71 windows per sample), so score A on them is identical.
The new windows are short: 456 windows, 1,535,245 bp, median 331 bp, 296 shorter than 1 kb, longest 40,717 bp. They are S288C#0 sequence that impg partition put in the partition of a region on another chromosome, so homologous to it: copies of that region elsewhere in S288C (paralogs, repeats).
Even with reads from S288C itself (pos.S288C.30), score A on them is 0.5221, and 61 of the 456 are NO_CALL.

Time (genotype-infer wall seconds, 16 threads on a shared node, load 150 to 200): sim.2 8.30 before, 20.61 after; sim.30 14.64, 170.34; sra.AIS 44.50, 335.19; pos.S288C.30 18.54, 311.64. Peak RSS about 360 MB before, 620 MB after.
Cause (pos.S288C.30 log): read-walk candidate hits rise from 12,752,271 to 103,052,708 and linked candidate pairs from 1,603,490 to 3,439,490,090, because reads in the repeat windows hit many candidates.
