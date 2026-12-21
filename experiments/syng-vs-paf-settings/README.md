# syng-vs-paf-settings

Problem: SYNG queries and alignment (PAF) queries disagree on which haplotypes span a region, because each tool bridges gaps with its own setting (`--syng-max-chain-gap` for SYNG, the merge distance `-d` for both).
Example (experiments/refine-syng, yeast12): in MAL1.core (S288C#0#chrVII:1070456-1078832) ABA#0 has two PAF pieces 15,832 bp apart, so SYNG at chain gap 30000 calls 4 spanning haplotypes and the PAF at `-d 10k` calls 3.
Here we score both tools, over a sweep of settings, against a truth that comes from neither tool, on 7,191 S288C regions and the 47 other haplotypes of sub48.

## Inputs (lambda01, impg main 9d150ec)

- Sequences: sub48 (48 haplotypes, experiments/fastga-tempdisk/00-subset.sh), `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/sub48/input/sub48.fa`, read only.
- PAF: the impg align default (FastGA `-H -f2` plus 1:1 filter) and its impg index, built by the sub48 agent, read only.
- SYNG index: `impg syng -f sub48.fa` (01-build.sh), 37 s, 505,256 KiB peak memory.
- Truth aligner: minimap2 2.26-r1175 `-x asm20 -c`, the 16 S288C#0 nuclear chromosomes as query onto each of the 47 other haplotypes as target (01-build.sh).
- Genes: SGD R64 GFF (`gene` and `transposable_element_gene`), placed on S288C#0 through a minimap2 `-x asm5 -c` alignment of the R64 chromosomes (02-regions.py).

## Truth (03-truth.py)

A haplotype spans a window [s, e) of length L when, with flank f = min(L, 1000) bp (the `--span-bp` of impg refine), the primary minimap2 records of one target contig and strand align at least 90% of the bases of the left flank [s, s+f) and of the right flank [e-f, e), the lifted flank ends are in colinear order, and the homolog span is at most L + 100 kb.
Deletions of any size in the haplotype and insertions up to 100 kb keep the haplotype spanning, which is the case the gap settings must bridge.
Bases that the CIGAR marks as inserted in S288C (absent in the haplotype) do not count as aligned, so a Ty element that is absent in a haplotype leaves its flank uncovered.
truth.tsv also writes the label at 50% and 100% flank coverage and at 20 kb, 50 kb and no insertion limit.
Truth intervals for the bp metrics are the lifted primary records clipped to the window, plus the homolog span when the haplotype spans.

Check by eye (tables/eyeball.*.tsv, minimap2 records next to the truth label and both tools):
- MAL1.core: 20 of 42 S. cerevisiae haplotypes span, 19 of them with an insertion of 4,802 to 22,707 bp. In AAR#0 one minimap2 record covers S288C#0#chrVII:931287-1084592, and its CIGAR has an 11,735 bp insertion at S288C 1076380 and a 197 bp deletion at 1073162-1073359. SYNG at chain gap 30000 reports AAR#0#chrVII:1067301-1087210, the same interval as the truth. The PAF has only AAR#0#chrVII:1067301-1073021, because FastGA did not align the 2,451 bp right of the insertion to this place.
- tile100k:unique:003 (chrIII:128164-228164): 37 of 42 haplotypes span, 35 of them with a deletion of 5,920 to 21,161 bp around S288C 153904-165070, in two to four colinear records (PAF 37, SYNG 33 at the paper settings). The truth calls AMM_1a#0 spanning (insertion 23,735 bp) although a 16.7 kb piece inside the tile aligns on the other strand: the definition looks only at the flanks.
- tile20k:ty:000 (chrI:141987-161987): the right flank is inside the S288C Ty1 YARCTy1-1 (160238-166162). Haplotypes without this Ty1 do not align the right flank and do not span (truth 6 of 42, PAF 6, SYNG 5 at the paper settings).
- tile5k:subtelomere:000 (chrI:779-5779): the homolog of several haplotypes sits on another chromosome end (ACA#0 chrVI:6692-11700). The truth and the PAF call 24 of 42, SYNG 2.

## Regions (02-regions.py)

7,191 regions on S288C#0: 6,624 SGD genes of at least 101 bp (impg refuses shorter ranges, 21 dropped), MAL1.core, and 566 seeded random tiles of 5, 20 and 100 kb, up to 100 per size and stratum, not overlapping within a size.
Stratum: subtelomere (overlaps the 25 kb at either chromosome end), else ty (overlaps one of the 46 SGD LTR_retrotransposon elements placed on S288C#0), else unique.
Halves, fixed before any result: tuning on chrI, III, V, VII, IX, XI, XIII, XV (3,160 regions), holdout on the even chromosomes (4,031 regions). A chromosome split keeps neighbouring genes and tiles in one half.
Tiles per size, stratum and half are in tables/regions.tsv (for example tile20k unique 38 tuning and 62 holdout, tile100k ty 12 and 18).

## Sweep (04-run.sh, 06-sweep.sh)

- PAF: `-d` 1k, 2k, 5k, 10k, 15k, 20k, 25k, 30k, 40k, 50k.
- SYNG: `--syng-max-chain-gap` 5000, 10000, 15000, 20000, 25000, 30000, 40000, 50000 at `-d` 1k, 10k and 30k (24 settings).
- Per setting, all 7,191 regions: `impg query -o bed` (projected intervals), `impg refine --max-extension 0` (refine off: support on the region as given) and, for the PAF, `impg refine` at its default extension (refine on: support on the refined window, scored against the truth of that window).
- SYNG refine on: not in the sweep. One run on all regions at chain gap 30000 and `-d 10k` (32 threads, cores 64-127 shared with other jobs) wrote no output in 54 min, and I stopped it (the PAF needs 35 s on average). Refine searches every pair of flank sizes, 51 x 51 pairs for a 100 kb tile, and each pair is a SYNG query.
- Spanning call: a haplotype in the `--support-output` of refine. Scored on the 42 S. cerevisiae haplotypes (cer42). S. paradoxus, S. eubayanus and S. kudriavzevii (non5) are in metrics.tsv but not used for choices: minimap2 asm20 aligns 3.0 Mb (CL216#0) and 5.2 Mb (CR85#0) of the 12.07 Mb S288C#0 to them.

## Selection (07-select.py)

Score, written in 07-select.py before it ran on the SYNG settings: F1 of the spanning calls, tuning half, cer42, all regions pooled. Settings within 0.0005 of the best F1 tie, and ties go to refine off, then the smallest `-d`, then the smallest chain gap.

| tool | setting | tuning F1 | holdout F1 | holdout precision | holdout recall | holdout bp recall | holdout bp precision | holdout off-chromosome bp |
|---|---|---|---|---|---|---|---|---|
| PAF, best | `-d 20k`, refine off | 0.9863 | 0.9877 | 0.9958 | 0.9797 | 0.9775 | 0.9907 | 12,268,357 |
| PAF, paper | `-d 10k`, refine off | 0.9861 | 0.9875 | 0.9958 | 0.9793 | 0.9750 | 0.9915 | 12,268,357 |
| PAF, top F1 | `-d 25k` to 50k, refine on | 0.9867 | 0.9883 | | | | | |
| SYNG, best | gap 10000, `-d 1k` | 0.9138 | 0.9202 | 0.9783 | 0.8686 | 0.9587 | 0.6255 | 328,810,201 |
| SYNG, paper | gap 30000, `-d 10k` | 0.9141 | 0.9202 | 0.9772 | 0.8695 | 0.9637 | 0.5901 | 376,658,419 |

The pooled F1 is flat: PAF 0.9842 (`-d 1k`) to 0.9863 (`-d 20k` to 50k), SYNG 0.9127 (gap 5000, `-d 1k`) to 0.9142 (gap 20000 to 50000, `-d 1k`).
23 of the 24 SYNG settings tie within 0.0005, so the tie rule, not the score, picks `-d 1k`.
Insertions and deletions above 1 kb are 1,132 of the 123,391 tuning spanning pairs (0.92%), so the pooled F1 hides the settings that bridge them.

## Bridging: recall by insertion or deletion size (10-indel.py)

Spanning recall, refine off, cer42, by the truth homolog length minus the region length. Tuning (holdout).

| setting | insertion 5-20 kb | insertion > 20 kb | deletion 5-20 kb | indel <= 1 kb |
|---|---|---|---|---|
| PAF `-d 10k` | 226/378 (213/315) | 0/24 (0/7) | 344/353 (732/743) | 119,903/122,259 |
| PAF `-d 20k` | 261/378 (274/315) | 2/24 (2/7) | 344/353 (734/743) | 119,904/122,259 |
| PAF `-d 40k` | 262/378 (276/315) | 18/24 (5/7) | 344/353 (734/743) | 119,904/122,259 |
| SYNG gap 5000 `-d 10k` | 193/378 (182/315) | 3/24 (1/7) | 308/353 (611/743) | 104,966/122,259 |
| SYNG gap 10000 `-d 1k` | 159/378 (160/315) | 4/24 (1/7) | 286/353 (619/743) | 104,968/122,259 |
| SYNG gap 30000 `-d 10k` | 239/378 (218/315) | 7/24 (5/7) | 310/353 (656/743) | 104,973/122,259 |
| SYNG gap 30000 `-d 30k` | 241/378 (224/315) | 9/24 (5/7) | 310/353 (657/743) | 104,964/122,259 |

MAL1.core (20 spanning in the truth): PAF calls 1 at `-d` 1k to 15k, 2 at 20k, 6 at 25k to 50k. SYNG calls 1 at `-d 1k` (every gap), 4 at gap 5000 or 10000 with `-d 10k`, 9 at gap 15000, 14 at gap 20000 to 50000 with `-d 10k`, 16 at `-d 30k` (every gap).

## Why the tools disagree with the truth (09-causes.py)

Missed spanning pairs, tuning, cer42 (tables/causes.tsv): PAF `-d 20k` 2,640 (no interval on the truth contig 1,876, one interval short by more than 50 bp 340, short by at most 50 bp 407, split by an unbridged gap 17). SYNG gap 30000 `-d 10k` 17,608 (no interval 9,781, short by more than 50 bp 6,987, short by at most 50 bp 834, split 6).
The SYNG losses come from regions where SYNG finds no homolog or a homolog shorter than the region, not from the chain gap. Example: gene YAL060W (chrI:35421-36872, 1,451 bp) gives AAR#0#chrI:19298-20729 on SYNG and 19298-20749 on the PAF. SYNG ends 20 bp early, and refine needs all 1,000 bp of each flank, so SYNG does not call AAR#0. SYNG also reports no ACA#0 interval for this gene.
SYNG extra calls (truth does not span) are 2,272 at gap 30000 `-d 10k` (PAF `-d 20k` 719), 1,414 of them in Ty regions, where SYNG precision is 0.3189 (PAF `-d 20k` 0.9810).

## Agreement between the tools (tables/select.agree.tsv)

Same spanning call on the region and haplotype, cer42: best settings 0.8468 tuning, 0.8534 holdout. Paper settings 0.8467 tuning, 0.8533 holdout. PAF-only calls outnumber SYNG-only calls 16,989 to 3,342 (tuning, best settings).
bp Jaccard of the query intervals: best settings 0.6540 tuning and 0.6030 holdout, paper settings 0.6241 and 0.5712.

## Run (lambda01, cores 64-127)

```
01-build.sh; python3 -I 02-regions.py $SGD hap/r64.paf $FA.fai regions/regions; python3 -I 03-truth.py regions/regions.tsv truth regions/truth.tsv
06-sweep.sh paf 2 16; R1=0 06-sweep.sh syng 4 8 10k 1k 30k
05-eval.py per setting, then 07-select.py, 09-causes.py, 08-eyeball.py, 10-indel.py (commands in logs/ on lambda01)
```

## Files

- Scripts: config.sh, 01-build.sh, 02-regions.py, 03-truth.py, 04-run.sh, 05-eval.py, 06-sweep.sh, 07-select.py, 08-eyeball.py, 09-causes.py, 10-indel.py, svp.py (liftover through the CIGAR).
- tables/metrics.tsv: every setting, refine off and on, half, haplotype set, class and stratum: spanning tp, fp, fn, precision, recall, F1, bp recall, bp precision, off-chromosome bp.
- tables/select.best.tsv, select.agree.tsv, indel.tsv, causes.tsv, eyeball.best.tsv, eyeball.paper.tsv, regions.tsv, runtime.tsv.
- On lambda01 only: the truth per region and haplotype (`/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-vs-paf-settings/tables/truth.tsv.gz`, 7.2 MB), the impg outputs per setting (`.../runs/`) and the logs (`.../logs/`).

## The 5 regions of yeast235/05-region.sh (region5/01-region5.sh, tables/region5.tsv, 2026-12-21)

PAF `-d` 10k, 15k, 20k, 25k, 30k and 40k on ACT1, ASP3, CUP1, ENA and MAL1 (sub48, 42 S. cerevisiae haplotypes, same truth).
Only MAL1 depends on `-d` for the spanning call: 3 of 31 spanning haplotypes at 10k and 15k, 4 at 20k, 8 at 25k, 30k and 40k, with 0 false calls at every `-d`.
From 25k to 40k all 5 regions give the same numbers.
Over the 4,031 holdout regions the bp precision is 0.9907 at 20k, 0.9888 at 25k and 0.9830 at 40k.
