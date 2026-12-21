# FastGA temporary disk, old against new `impg align` default, 48 haplotypes

The problem: on 2026-12-21 one FastGA all-pairs run with the current `impg align` default (impg 9d150ec, FastGA haplotype seeds `-H -f2`, then a 1:1 filter) on the 176 haplotypes of scrap135-outgroups.fa used more than 1,650 GB of temporary disk in 13 min (`experiments/scrap135-run`), while the old default (impg 3e984eb, plain FastGA all pairs) aligned 235 haplotypes on the same disk on 2026-12-05.
Here we measure the peak temporary disk of both defaults on 48 haplotypes, with the same impg build, and scale it to 176.

## Input

48 of the 176 haplotypes (`results/sub48.haplotypes.tsv`, 1,234 contigs, 572,101,780 bp), species in proportion to the 176 by largest remainder of 48 x share: 43 S. cerevisiae (S288C#0 plus 42 drawn), 3 S. paradoxus, 1 S. eubayanus, 1 S. kudriavzevii (CR85#0), and 0 of S. arboricola, S. mikatae and S. uvarum (1 of 176 each, 0.27 of 48).
Draws use a fixed seeded order (`00-subset.sh`).

## Flags

Both runs use the build `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec`, `impg align --format paf --aligner fastga --sparsify none -t 32`, each with its own `--temp-dir`, on lambda01 CPUs 64-95 (NUMA node 1, `--membind=1`), one after the other.

- Old default: `--fastga-global-seeds --num-mappings many:many`. In impg 3e984eb, `AlnOpts` sets `--num-mappings` to many:many (src/main.rs line 2045), FastGA gets no `-H` and `-f` = haplotypes x `--fastga-frequency-multiplier` (default 1), at least 10 (src/commands/align.rs lines 472-474, `MIN_FASTGA_FREQUENCY` 10). The other filter defaults (`--overlap 0.95`, `--scaffold-jump 50k`, `--scaffold-mass 10k`, `--scaffold-filter many:many`) are the same in sweepga 95447ce (pinned by 3e984eb) and 81ee448 (pinned by 9d150ec). On 9d150ec these flags gave the FastGA call `FastGA -T32 -f48 sub48.fa sub48.fa` and the filter `num-mappings many:many`.
- New default: no flags. FastGA call `FastGA -T32 -H -f2 sub48.fa`, filter `num-mappings 1:1`.

## Measurement

`monitor.py` samples every 2 s, until the run ends: the regular files that the run's processes (impg, FastGA and their children) hold open after deleting them, counted once per inode, plus the files in the run's temp dir.
FastGA unlinks its `_pair.PID.N.N` seed-pair files right after opening them, so `du` does not see them.
We report the apparent size (`st_size`) and the allocated disk (`st_blocks` x 512): the allocated disk is the number to move, because it is what the disk loses.
Check of the method: the drop of free space on `/mnt/nvme3n1` (`df`) during each run equals the peak allocated temp disk within 0.5 GB (old: drop 116.2 GB, peak 115.7 GB; new: drop 286.9 GB, peak 286.6 GB).
A watchdog in `monitor.py` stops the run if the disk has less than 200 GB free; it did not fire.

## Result (`results/runs.tsv`)

| | old default | new default |
|---|---|---|
| peak temp disk, allocated | 115.7 GB | 286.6 GB |
| peak temp disk, apparent size | 80.7 GB | 192.3 GB |
| of which deleted-but-open | 67.7 GB | 185.8 GB |
| time of the peak after start | 40 s | 121 s |
| lowest free space on /mnt/nvme3n1 | 1,743.6 GB | 1,570.4 GB |
| wall | 389 s | 770 s |
| CPU user + sys | 3,641 + 116 s | 8,608 + 270 s |
| peak RSS (process tree) | 7.6 GB | 15.7 GB |
| PAF | 2,586,326,550 bytes, 833,039 lines | 3,800,040,485 bytes, 1,068,146 lines |
| S288C#0 nuclear bp (12,157,149) covered by S. kudriavzevii CR85#0 | 1,665,934 | 10,097,577 |
| CPUs 64-95 busy in the 2 s before start (other users) | 48.6% | 99.1% |

Other users' jobs ran on CPUs 64-95 during both runs, more during the new run, so the wall times are not a clean comparison; the CPU times are.

## Scaling to 176 haplotypes

By haplotype pairs as n^2, (176/48)^2 = 13.44 (n(n-1)/2 gives 13.65).

| | old default | new default |
|---|---|---|
| allocated temp disk at 176 | 1,556 GB | 3,853 GB |
| apparent temp size at 176 | 1,085 GB | 2,586 GB |

With 1.7 TB free and the watchdog at 200 GB free, a run can use 1.5 TB: the new default (3.85 TB) does not fit, consistent with the >1,650 GB still growing in scrap135-run try 3; the old default (1.56 TB) is at the limit and fits only if the allocated disk grows slower than n^2.
The 2026-12-05 old-default run on 235 haplotypes (FastGA `-f235`, an older FastGA fork commit through impg 3e984eb) predicts 2,774 GB by the same n^2 rule; we did not log its free space, so we cannot tell whether it used that much.

## Scripts

`config.sh` (settings), `00-subset.sh` (the 48 haplotypes), `01-run.sh NAME FLAGS` (one run under `monitor.py`, one row of `runs.tsv`), `monitor.py`, `paf_stats.py` (copy of `experiments/hapseeds/paf_stats.py`, for the S. kudriavzevii coverage), `run-all.sh` (both runs).
Run on lambda01 2026-12-21 14:42 to 15:02 CET in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-tempdisk`; both PAFs are kept there in `runs/{old,new}/aln/`, the temp dirs are empty.
