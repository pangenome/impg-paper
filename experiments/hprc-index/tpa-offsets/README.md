# TPA record positions in the impg index

Problem: the impg index stored the number of each TPA record, so every query read the whole `.tpa.idx` to turn a number into a file position.
Fix: the index stores the position (tpa branch `feat/stream-record-positions`, impg branch `feat/tpa-record-offsets`).

Before = impg 9d150ec, after = the impg branch, 466 HPRC r2 TPA files on octopus09 (`tables/hprc/`).

- Index, 48 threads: 1,132 to 136 s wall, 122,259,612 to 115,192,536 KiB, no `.tpa.idx` needed.
- Output: 300 of 300 approximate and 400 of 400 exact queries identical (10 kb to 10 Mb; the exact 'before' outputs come from the earlier hprc-index run).
- Query times: use the clean rerun in `../../night-recheck/README.md`. The times here shared octopus09 with other jobs after 21:07 CET.
- yeast12: 41 of 41 outputs identical for the PAF and both TPA inputs (`tables/yeast12.md5.tsv`).
