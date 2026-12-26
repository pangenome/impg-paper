# Ty copies between chromosomes on sub48 (2026-12-22)

Question: how much of the Ty retrotransposon and LTR sequence of the 48 haplotypes do FastGA, wfmash and SYNG report on a chromosome other than the queried one? This replaces the numbers of `experiments/sweepga-filter` (11 haplotypes, old FastGA seeds).

- `01-run.sh` (octopus05, 2 min): copies of the SGD R64 repeats in sub48 (minimap2, at least half of the feature, identity at least 0.80), then `impg query -d 0` of the 128 S288C#0 tiles of 100 kb with impg e6a5f90 on the FastGA PAF (impg align default, 9d150ec), the wfmash all-pairs PAF and the SYNG index (default seeds, `--syng-max-chain-gap 30000`). Rows classified with the scripts of `experiments/sweepga-filter`.
- `02-raw.sh` (octopus10): FastGA alignments without the sweepga filter.
- `03-unique.py`: Ty and LTR bp reached, each base counted once.
- `04-filter.py`: Ty and other bp of the unfiltered alignments that a filtered PAF keeps, on the same and on other chromosomes.
- `05-stages.sh` (octopus10, 1 h): the same tiles projected through the unfiltered alignments and through two more alignments, one with only the 1:1 step of the default filter (`--scaffold-jump 0`), one with only the scaffold step (`--num-mappings many:many`).
- `06-syng-default.sh` (octopus05, 2026-12-26): the SYNG tiles again with impg 46ffa18, whose default search looks for 4, then 3, then 2 syncmers in a row (impg PR 470), next to e6a5f90 (5 in a row), which gives the numbers of `01-run.sh` again.

`unique.tsv`: the haplotypes hold 10,622,676 bp of Ty and LTR sequence in 14,007 intervals. The share reached on another chromosome is 0.0095 with FastGA, 0.0350 with wfmash and 0.6822 with SYNG. For the 1,051 intervals of at least 5 kb (6,575,079 bp) it is 0.0022, 0.0241 and 0.9882.
On the same chromosome it is 0.2832, 0.8512 and 0.8901: with its default seeds FastGA also leaves out most Ty copies at the same position.
Rows on other chromosomes, all content (`summary.tsv`): FastGA 33.62 Mb, wfmash 31.63 Mb, SYNG 184.49 Mb, of which 93.49 Mb are Ty and LTR sequence (a base reached from several tiles counts once per tile).

The filter, not FastGA, removes the copies on other chromosomes. Without a filter FastGA reaches 0.5487 of the Ty and LTR sequence on another chromosome, with only the 1:1 step 0.1781, with only the scaffold step 0.0852, with both (default) 0.0095.
`filter.tsv`: of the 345.86 Mb of Ty sequence that FastGA aligns between chromosomes, the 1:1 step alone keeps 0.1398, the scaffold step alone 0.0864, both 0.0033. Of the other sequence aligned between chromosomes they keep 0.6799, 0.7464 and 0.6459.
On the same chromosome FastGA without a filter reaches 0.3623, less than wfmash (0.8512) and SYNG (0.8901), so there the filter is not the main cause.
With the default search of impg 46ffa18, SYNG reaches 0.6772 of the Ty and LTR sequence on another chromosome (0.6822 with e6a5f90) and 0.8871 on the same chromosome (0.8901), with 156.19 Mb of rows on other chromosomes (184.49 Mb).
