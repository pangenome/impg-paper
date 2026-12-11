# syng-gapped-seeds

Question: does a SYNG walk seed (5 consecutive syncmers matched exactly in the GBWT) find more homologous sequences if one inner syncmer may be absent or changed (`--syng-seed-max-skip 1`, impg branch `feat/syng-seed-max-skip`, commit bd24a7e, local only, from main a37c3ee)?

Skip-one matching, for each inner step j of the seed (the two end syncmers are never skipped): deletion (query syncmer j+1 absent in the target, next node j+2 at the summed offset), substitution (a different node x in place of j+1, then j+2, with the two offsets summing to the query offset), insertion (an extra node x between j and j+1, offsets summing to the query offset). Offsets must match exactly. Branch occurrences come from `syngBWTadvanceRank`, grouped into ranges by (node, offset) and consecutive rank. `--syng-seed-skip-max-range` (default 1000) skips the substitution and insertion branches for a range wider than that many occurrences and counts each skip (`skip_ranges_capped`). Default `--syng-seed-max-skip 0` runs the old code path.

All runs are on lambda01 in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-gapped-seeds` (W). It reuses the sequences, SYNG indexes, tiles and truth (impg on the FastGA PAF) of `experiments/syng-offset-slack`. Tables in `tables/` here are copies of `W/tables`.

Tuned case: the 8 human SD tiles, recall against impg on PAF, for HG002 and for the other HPRC haplotypes. Holdouts, never tuned on: alpha and HSat noise, same-chromosome bp outside truth and time, unique and VNTR recall, yeast11-cer recall and noise.

| script | what it does |
|---|---|
| `config.sh` | paths, builds, `--syng-max-chain-gap 30000`, `P` parallel queries on `CORES` |
| `00-build.sh` | builds impg main a37c3ee and the branch (from a git bundle), runs the branch unit tests (`cargo test --lib syng::`) |
| `01-runs.sh` | main, max-skip 0 and max-skip 1 on the 40 human tiles (one core per tile) and on yeast11-cer, at the same time on separate core ranges, with `SYNG_EMIT_PROFILE=1`; identity of main vs max-skip 0 (`tables/identity.tsv`), skip counters (`tables/skip_counters.tsv`), `score.py` (`tables/human.tsv`, `tables/yeast-cer.tsv`) |
| `02-sd-range.sh` | tuning on the 8 SD tiles only: max-skip 1 with `--syng-seed-skip-max-range` 10000 and 1000000 (`tables/sd-range.tsv`) |
| `query.sh`, `timed.py`, `score.py`, `compare.py` | copies from `experiments/syng-offset-slack` |

Group files: `human5.groups`, `yeast11-cer.groups`.

## Results (2026-12-10 and 2026-12-11, lambda01, main, max-skip 0 and max-skip 1 run at the same time, load about 160)

Default is unchanged: max-skip 0 gives the same BED as main on all 40 human tiles (sha 3292ea0f6a782d74) and all 129 yeast11-cer tiles (sha 940c0256c7ec0e33), with 0 skip hits.

| tile class (8 tiles each) | recall HG002 main / skip 1 | recall HPRC main / skip 1 | outside truth, same chromosome Mb main / skip 1 | other chromosomes Mb main / skip 1 | user CPU s main / skip 0 / skip 1 |
|---|---|---|---|---|---|
| SD (tuned) | 0.7747 / 0.7778 | 0.7682 / 0.7709 | 1.131 / 1.136 | 1.303 / 1.304 | 150.9 / 149.3 / 147.6 |
| unique | 1.0000 / 1.0000 | 1.0000 / 1.0000 | 0.008 / 0.008 | 0.228 / 0.228 | 146.8 / 152.0 / 151.5 |
| VNTR | 0.9978 / 0.9978 | 0.9974 / 0.9974 | 0.039 / 0.039 | 0.048 / 0.048 | 148.3 / 149.3 / 147.9 |
| alpha satellite | 0.9831 / 0.9830 | 0.9871 / 0.9872 | 101.853 / 101.842 | 35.231 / 35.256 | 1472.4 / 1422.8 / 1482.4 |
| HSat2/3 | 0.9235 / 0.9258 | 0.6597 / 0.6677 | 413.712 / 416.073 | 0 / 0 | 18844.0 / 19958.9 / 20280.6 |

Yeast11-cer (129 tiles): recall 0.9889 / 0.9894, outside truth 3.941 / 3.957 Mb, other chromosomes 32.790 / 32.955 Mb, user CPU 115.1 / 113.1 / 113.4 s (main / skip 0 / skip 1).

Skip counters at max-skip 1 (`tables/skip_counters.tsv`, kept seeds 66,416 human, 187,946 yeast in all runs): skip hits 15,688 human (SD 2,032, HSat 8,160, alpha 5,045, unique 321, VNTR 130) and 11,535 yeast. The range limit 1000 skipped 43,075 ranges on human (HSat 22,783 in 8 tiles, alpha 19,927 in 8, unique 147 in 7, SD 133 in 5, VNTR 85 in 4) and 0 on yeast.

SD tuning of the range limit (`tables/sd-range.tsv`): limit 1000, 10000 and 1000000 give the same SD recall (HG002 0.7778, HPRC 0.7709). Limits 10000 and 1000000 add 3 rows and 0.015 Mb on other chromosomes (1.304 to 1.319 Mb), so we keep 1000. We did not run HSat or alpha tiles without the limit.
