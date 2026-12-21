# scrap135-outgroups paper run

Goal: every analysis of the paper (yeast235 steps 02 to 08) on the full input `scrap135-outgroups.fa` (176 haplotypes, 4,667 contigs, 2,091,237,845 bp) with one impg main commit, 9d150ec, and the current FastGA default of `impg align` (haplotype seeds, FastGA `-H -f2`, then 1:1 filtering), as the yeast12nd rerun did on 12 haplotypes (`experiments/hapseeds/12-rerun-yeast12.sh`).

## Scripts

- `run.sh SHA` (on lambda01, in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/scrap135-run`): copies `yeast235/scripts` to `scripts-SHA7`, points `config.sh` at `/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec`, adds the commit as an 8th column of every `steps.tsv` row, limits `align_inputs` to FastGA (no wfmash sets) and gives each FastGA run its own temp directory. Then: SYNG of the 156 S. cerevisiae haplotypes, FastGA PAF, 1ALN, TPA one after the other on cores 64-95, `03-index.sh`, then `06` and `08` on cores 64-95 next to `05` and `07` on cores 96-127, 32 threads each. A watchdog stops the run's FastGA when `/mnt/nvme3n1` has less than 200 GB free.
- `collect.sh` (on the laptop): copies the cost tables and the small result tables into `results/`.

## Status, 2026-12-21: stopped at the first alignment, temp disk

| Step | Result | Wall | CPU (user) s | Peak RSS |
|---|---|---|---|---|
| SYNG index, 156 S. cerevisiae haplotypes | exit 0 | 53 s | 60 | 0.6 GB |
| FastGA PAF, try 1 (next to 1ALN) | exit 1, `FastGA: IO write to file .../_pair.*.N failed` | 8 min 05 s | 7,842 | 2.3 GB |
| FastGA 1ALN, try 1 (next to PAF) | exit 1, same error, same second | 7 min 06 s | 5,893 | 2.3 GB |
| FastGA PAF, try 2 (alone) | stopped by the watchdog at 183 GB free | 9 min 07 s | 12,105 | 2.3 GB |
| FastGA PAF, try 3 (alone, after the user freed 551 GB) | stopped by the watchdog at 185 GB free | 13 min 21 s | 14,756 | 2.3 GB |

One FastGA run on the 176 haplotypes writes its seed-pair files (`_pair.PID.N.N`, unlinked right after opening, so `du` does not see them) to the temp directory: in try 2 the free space of `/mnt/nvme3n1` went from 1,391 GB (13:43:26 CET) to 183 GB (13:52:17 CET) and was still falling; it came back to 1,390 GB when the run stopped (`results/disk.try2.tsv`, seconds since start and GB free every 10 s). In try 1, two FastGA runs at once both failed with the write error within one second (13:30:49 and 13:30:50 CET); we did not log the free space then, and it was 1,406 GB 49 s after the failure (13:31:38 CET). In try 3 the free space went from 1,835 GB (14:10:42 CET) to 185 GB (14:23:22 CET, 780 s after the start), so one FastGA run on 176 haplotypes needs more than 1,650 GB of temp disk, and the use was still growing when the watchdog stopped it (`results/disk.try3.tsv`). The 3.5 h, 63 GB prediction (`experiments/hapseeds`, scaling fit up to 96 haplotypes) did not cover temp disk.

Logs on lambda01: `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/scrap135-run/logs-try1/`, `logs-try2/`, profiles in `align-failed-diskfull/` and `align-failed-watchdog/`. `results/steps.failed.tsv` has the profile lines (name, exit, wall, user s, sys s, peak RSS KiB of one process, peak RSS KiB of the process tree, bytes in the output directory).
