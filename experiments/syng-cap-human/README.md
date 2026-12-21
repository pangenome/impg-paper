# syng-cap-human

Question (user 2026-12-21): does the SYNG seed cap "c copies per haplotype" (`--syng-seed-max-occurrences` = c x 2 x N, N = haplotypes in the SYNG index, both GBWT orientations counted, impg src/syng.rs:4275-4277) generalize from yeast to human, where real multi-copy genes exist?
In yeast (sub48, holdout, experiments/syng-offtarget-fixes) c = 3 cut off-chromosome bp from 379.76 to 40.93 Mb, with subtelomere recall 0.6791 -> 0.5764 and Ty recall 0.8217 -> 0.7239.

All runs on lambda01, cores 64-127, shared with other users' jobs (load average 200 to 290 on 256 logical CPUs), 8 threads per job, 4 settings at a time, in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-cap-human` (W). Wall times are noisy, compare user seconds.

## Data

- SYNG index: the per-chromosome indexes of experiments/genotype-human (fair run, `genotype-human/fair/syng/CHR/panel`): the 77 haplotypes of the chromosome partition (38 HPRCy1 samples x 2 + CHM13) plus GRCh38, so N = 78 in every chromosome. c = 2, 3, 5, 10, 20 gives caps 312, 468, 780, 1,560, 3,120.
- Truth: impg on COSIGT's minimap2 PAF (`-x asm20 --eqx -c` of each chromosome partition to the GRCh38 chromosome, `genotype-human/cosigt-run/results/minimap2/CHR/CHR.paf.gz`), the same commands and `-d 10k` as SYNG (`02-run.sh paf`).
- Regions (`01-regions.sh`, `tables/regions.tsv`): the 326 COSIGT CMRG regions used in every genotype run (pilot and holdout use the same regions), split into `cmrg_sd` (86 regions overlapping a UCSC hg38 genomicSuperDups segmental duplication by at least 1 bp) and `cmrg_nonsd` (240), plus `multicopy` (7): Ensembl GRCh38 gene bodies of AMY1A, NBPF10, SMN1, RHD, CYP2D6, LPA and one LPA KIV-2 unit (chr6:160617989-160623535, 5,546 bp, from a minimap2 self-alignment of LPA).
- Copy truth (`04-copies.sh`), independent of impg: minimap2 2.26 `-x asm20 -c --eqx` with the GRCh38 sequence of AMY1A, SMN1, RHD, CYP2D6 and the KIV-2 unit as target and every contig of the partition as query, so each copy on a contig is its own hit. A copy = hits with identity >= 0.9 and target coverage >= 0.5, overlapping hits merged. A copy is found when the setting's intervals cover >= 50% of it. NBPF10 and the whole LPA gene are not counted: their base-level alignment took 1,000 s for 23 of 526 chr1 contigs.

## Settings (`03-sweep.sh`)

- `main.*`: impg main 9d150ec. `fix3.*`: impg fix/syng-missing-pairs 3bb2a37 (one walk seed per query syncmer) with `--syng-seed-walk-anchors 3`.
- `default`: impg defaults (`--syng-seed-drop-top-fraction 0.0005`, no cap). `cap<c>`: `--syng-seed-drop-top-fraction 0 --syng-seed-max-occurrences c x 156` (as `cap<c>` of syng-offtarget-fixes).
- Every SYNG run: `impg query -o bed` and `impg refine --max-extension 0 --support-output` (`02-run.sh`, as syng-missing-pairs), `-d 10k`, `--syng-max-chain-gap 30000`.

## Scoring (`05-eval.py`)

As syng-missing-pairs and syng-offtarget-fixes, with the PAF in place of the minimap2 truth: spanning precision and recall of the refine support (haplotype spans 1 kb at both region edges) against the PAF's support, bp recall and bp precision of the query intervals against the PAF intervals per region and haplotype. GRCh38 (the query) is not scored, 77 haplotypes per region.
Each index holds one chromosome, so off-chromosome bp does not exist here. In its place: `offtarget_bp` = output bp outside the PAF intervals, `far_bp` = output bp more than 1 Mb outside the span of the pair's PAF intervals on the contig, or on a contig without PAF interval.
Tables: `tables/metrics.tsv` (setting x stratum and multi-copy region), `tables/regions.tsv.gz` (setting x region), `tables/copies.tsv` (setting x copy region), `tables/copies.hap.tsv.gz` (setting x copy region x haplotype), `tables/runtime.tsv`.

## Results (2026-12-21, tables/metrics.tsv, tables/copies.tsv, tables/runtime.tsv)

No tested cap can be a default: every cap loses NBPF10, and caps up to 10 also lose LPA and its KIV-2 repeat.

| setting | spanning recall, 326 CMRG without / with segmental duplications | NBPF10 | LPA | LPA KIV-2 | AMY1A copies found of 394 | bp precision, all regions | user s, query + refine |
|---|---|---|---|---|---|---|---|
| main default | 0.9873 / 0.9508 | 1.0000 | 1.0000 | 1.0000 | 294 | 0.8496 | 1,127 |
| main cap 2 | 0.9852 / 0.9581 | 0 | 0 | 0 | 0 | 0.9691 | 686 |
| main cap 3 | 0.9855 / 0.9571 | 0 | 0.0130 | 0 | 0 | 0.9587 | 700 |
| main cap 5 | 0.9839 / 0.9551 | 0 | 0.0130 | 0 | 294 | 0.9333 | 714 |
| main cap 10 | 0.9839 / 0.9530 | 0.1688 | 0.1429 | 0 | 294 | 0.9151 | 815 |
| main cap 20 | 0.9858 / 0.9499 | 0.3896 | 1.0000 | 1.0000 | 294 | 0.9030 | 875 |
| fix3 default | 0.9941 / 0.9656 | 1.0000 | 1.0000 | 1.0000 | 294 | 0.6873 | 5,583 |
| fix3 cap 3 | 0.9941 / 0.9619 | 0.2468 | 0.0390 | 0 | 0 | 0.9310 | 2,954 |
| fix3 cap 20 | 0.9941 / 0.9656 | 0.8831 | 1.0000 | 1.0000 | 294 | 0.8613 | 3,056 |

SMN1 (148 of 148 copies) and RHD (142 of 142) are found at every setting; CYP2D6 finds 91 of 91 copies except at cap 2 (82).
Limit of the bp precision: the PAF used as truth holds few paralogous copies (AMY1A 90 of 394, SMN1 105 of 148, RHD 64 of 142, CYP2D6 72 of 91, KIV-2 0 of 220), so the SYNG intervals on real extra copies count as off-target.
Genotyping: `gtcheck` ran one sample (HG00438) on chr22 only, so the effect of a cap on genotype accuracy is not measured here.
