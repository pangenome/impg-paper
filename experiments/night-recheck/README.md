# Recheck of the runs behind the paper (night of 2026-12-21, on octopus, tux and lambda01)

Work directory `/moosefs/guarracino/tmp/impg-paper/night-recheck` on every host. impg main de8d3a9 (new FastGA f43c3a3), TPA branch e544037 (record positions, main merged), old impg 9d150ec.

| script | check | result |
|---|---|---|
| `01-build-test.sh` | every test of tpa 9398838, impg main and the TPA branch | tpa 57 of 57. impg 1,050 passed and 3 failed on octopus01, the same 3 on both, because octopus01 has no `/usr/bin/time`: on lambda01, which has it, the test file passes 7 of 7 on both |
| `02-equal.sh`, `02-compare.sh` | same outputs from the three impg versions, 1 and 32 threads, PAF and TPA, on yeast12 and sub48 | old against main and old against the TPA branch: 286 of 286 outputs identical each. 1 against 32 threads: 240 of 240. PAF against TPA: 49 of 71 in all three versions, because TPA stores no CIGAR and impg realigns the segments (example: CUP1 border 194,475 with PAF, 194,474 with TPA) (`tables/equal.summary.txt`, `tables/equal.md5.tsv`) |
| `03-align.sh` | sub48 FastGA alignment, main twice against the stored PAF of 9d150ec | 1,068,146 records in all three, same sorted md5 5045eb0d (`tables/align.tsv`) |
| `04-hprc-time.sh` | HPRC r2 query times on octopus05 with no other job (load at most 1.96) | approximate queries, before and after, median: 10 kb 5.35 and 0.11 s, 100 kb 6.14 and 0.08 s, 1 Mb 9.55 and 0.08 s, 300 of 300 outputs identical; exact queries after: 3.76, 4.80 and 16.02 s (`tables/hprc/`) |
| `05-rules.sh` | both introgression rules on the same 173 confirmed D'Angiolo intervals | nearest species 173 found, 495,004 bp false interior; at least 10 kb 8 found, 20,108 bp; at least 10 kb with the query's own clade hidden 78 found, 146,926 bp |
