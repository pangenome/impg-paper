# Ty copies between chromosomes on sub48 (2026-12-22)

Question: how much of the Ty retrotransposon and LTR sequence of the 48 haplotypes do FastGA, wfmash and SYNG report on a chromosome other than the queried one? This replaces the numbers of `experiments/sweepga-filter` (11 haplotypes, old FastGA seeds).

- `01-run.sh` (octopus05, 2 min): copies of the SGD R64 repeats in sub48 (minimap2, at least half of the feature, identity at least 0.80), then `impg query -d 0` of the 128 S288C#0 tiles of 100 kb with impg e6a5f90 on the FastGA PAF (impg align default, 9d150ec), the wfmash all-pairs PAF and the SYNG index (default seeds, `--syng-max-chain-gap 30000`). Rows classified with the scripts of `experiments/sweepga-filter`.
- `02-raw.sh` (octopus10): FastGA alignments without the sweepga filter.
- `03-unique.py`: Ty and LTR bp reached, each base counted once.

`unique.tsv`: the haplotypes hold 10,622,676 bp of Ty and LTR sequence in 14,007 intervals. The share reached on another chromosome is 0.0095 with FastGA, 0.0350 with wfmash and 0.6822 with SYNG. For the 1,051 intervals of at least 5 kb (6,575,079 bp) it is 0.0022, 0.0241 and 0.9882.
On the same chromosome it is 0.2832, 0.8512 and 0.8901: with its default seeds FastGA also leaves out most Ty copies at the same position.
Rows on other chromosomes, all content (`summary.tsv`): FastGA 33.62 Mb, wfmash 31.63 Mb, SYNG 184.49 Mb, of which 93.49 Mb are Ty and LTR sequence (a base reached from several tiles counts once per tile).
