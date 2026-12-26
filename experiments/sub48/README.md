# sub48: the analyses that waited on scrap135, on 48 haplotypes

User decision 2026-12-21: ignore scrap135 for now and run every analysis that waited on it on the intermediate set sub48.
sub48 holds 48 haplotypes of 47 strains (43 S. cerevisiae, 3 S. paradoxus, 1 S. eubayanus, 1 S. kudriavzevii), 1,234 contigs, 572,101,780 bp, built by `experiments/fastga-tempdisk/00-subset.sh` from scrap135-outgroups.fa (list in `experiments/fastga-tempdisk/results/sub48.haplotypes.tsv`, sha256 of sub48.fa bb2eb0fb927e).
Every step uses impg main 9d150ec and the current `impg align` default (FastGA -H -f2, then 1:1 filtering).

## Scripts

- `01-run.sh` (lambda01, cores 96-127 and 192-255, 32 threads, in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/sub48`): copies the sub48 input and the PAF of the fastga-tempdisk `new` run (same impg, exit 0, 770 s wall, `experiments/fastga-tempdisk/results/runs.tsv`), checks both byte for byte, runs `yeast235/scripts` from a copy pointed at this directory, indexes the PAF, and runs step 07 (`07-fig5.sh`) unchanged: `impg depth`, PHRs (`impg untangle` -w 5000 + `phr_count.py`, 2026 window rule) and introgression (`impg untangle` -w 1k per S. cerevisiae haplotype + `introgression_call.py`, margin 0.1, bridge 5 kb, segments of at least 10 kb).
  Only `fastga.none.paf` is indexed, the Fig. 5 set; the scrap135 plan also ran 07 on the same alignments in 1ALN and TPA.
- `y3-align.sh SPARSIFY THREADS` (octopus05 none, octopus09 giant:0.99, octopus08 tree:5:2:0.05, 46 threads): `experiments/paper-placeholders/y3-align.sh` with only the input (sub48.fa) and the work directories changed: wfmash alignments of one sparsification strategy, index, and the 128 100-kb tiles of S288C#0 projected at transitive depth 1, 2, 3.
- `collect.sh` (laptop): copies the tables into `results/`, runs `paper-placeholders/y3-recall.py` and `y3-recall-unique.py` (Y3) and `paper-placeholders/y78-summary.py` (Y7, Y8), and draws `sub48.png` and `sub48.pdf` with `plot.py`.

## Results

- Y7, conservation (`results/sub48.y7.classes.tsv`, `results/sub48.y7.depth.tsv`).
- Y8, PHRs (`results/sub48.y8.phr.tsv`, `results/sub48.y8.arms.tsv`, calls in `results/phr.tsv`).
- Y3, recall of sparse wfmash sets against wfmash all pairs (`results/y3.recall.tsv`).
- Introgression (`results/introgression/`): AIS positive control in `positive_control.tsv`, kept calls per haplotype in `summary.tsv`, every segment in `segments.fastga.none.paf.*.tsv`.
  No Alpechin haplotype (AHL, AIE, AVB, CPG_1a) is in sub48, so the D'Angiolo 2020 truth cannot be scored here.
- Costs: `results/steps.tsv` (lambda01 steps, 8th column the impg commit), `results/y3/*/time.tsv` (octopus, wall s).

## Numbers (2026-12-21)

- Y7: 331,499,736 of 572,101,780 bp (0.5794) have a homolog in all 47 samples, 206,087,593 (0.3602) in 24 to 46, 13,327,155 (0.0233) in 5 to 23 and 21,187,296 (0.0370) in at most 4, 10,473,280 of them (0.0183) only in the sample itself (`results/depth.tsv`, `results/sub48.y7.classes.tsv`).
  Corrected on 2026-12-26: step 07 used the default mode of `impg depth`, which gave 0.7123, 0.2058, 0.0197 and 0.0622. That mode joined neighbor intervals whose number of samples differed by at most 5% and gave both the higher number (`--merge-tolerance` 0.05, 0 since impg 8ab755b), and it reports each base once, so a later row lacks the homologs of earlier rows. `yeast235/depth_classes.sh` runs region mode (`-b`) on every sequence, which counts every homolog of every base.
- Y8: 227 of 2,394 sequence ends carry a PHR (107 left, 120 right), in all 43 S. cerevisiae haplotypes and in none of the 5 of other species, 5 to 55 kb, median 15 kb, 4,055,000 bp. Most are on the right end of chrXIII (22) and on the left ends of chrVI (20), chrXV (19), chrXVI (19) and chrX (18) (`results/sub48.y8.phr.tsv`, `results/sub48.y8.arms.tsv`).
  Corrected on 2026-12-26: `phr_count.py` started the right-end scan of a sequence longer than 500 kb at position 500 kb and not at its end, so it gave 23 right ends and 130 ends in all. The left ends and the right ends of sequences up to 500 kb did not change. Example: S288C#0#chrIV has 1,566,853 bp, and the old scan looked at 480 to 500 kb. Check with a known answer (`phr-untangle`, 48 simulated flanks of 100 kb, 36 with a PHR, `--max 60000`): the old script misses all 18 right-end PHRs, the corrected one has 48 of 48 flanks right.
  17 of the 227 ends lie on chromosomes in more than one piece. The rule needs 5 hits on each of 2 chromosomes, so it can miss PHRs of the other species (3, 1 and 1 haplotypes). The 12-haplotype set does not change (1 of 600 ends).
- Y3: `results/y3.recall.tsv` (paper-placeholders/y3-recall.py) merges per (tile, target sequence), so a target base reached from two tiles counts twice: all pairs 517.8, 552.0, 634.1 Mb at depth 1, 2, 3, more than the 572.1 Mb of sequence at depth 3.
  `y3-recall-unique.py` merges per target sequence over all tiles (`results/y3.recall.unique.tsv`, all pairs 517.0, 529.4, 533.0 Mb): the 5-nearest tree set (tree:5:2:0.05) has recall 0.1813, 0.9141, 0.9888 and the giant:0.99 set 0.0464, 0.0470, 0.0474, so the drop from depth 2 to 3 (0.8821 to 0.8524) came from the multiplicity and does not stay. The figure uses the unique table.
  Cause of the giant:0.99 values: its 246 ordered haplotype pairs form a star around the S. eubayanus haplotype CL216#0 (46 of 47 partners), and the CL216#0 alignments hold 110 records, 4,965,136 bp of blocks (S288C#0 to CL216#0 44,496 bp), so projection through the hub reaches 47 haplotypes by depth 3 but only 25,352,398 bp (measured on octopus01:/moosefs/guarracino/tmp/impg-paper/sub48-y3/giant_0.99/aln/alignments.paf).
- Introgression: AIS positive control 275,000 of 285,396 bp (AIS#2 chrVI), 1,053,000 of 1,082,781 (AIS#2 chrVII), 45,000 of 46,370 (AIS#1 chrIV) called S. kudriavzevii, 0 bp outside; each denominator is the known introgressed region of ScRAP Fig. 4e (AIS#1 chrIV 0 to 46,370 of 1,501,747 bp), not the chromosome. Calls: AIS#1 chrIV 1,000-46,000; AIS#2 chrVI 2,000-277,000; AIS#2 chrVII 38,000-530,000, 531,000-701,000, 706,000-895,000, 903,000-1,008,000, 1,009,000-1,106,000 (`results/introgression/positive_control.tsv`).
  S. paradoxus: 13 segments, 175,000 bp, in CPA_1a#0 (8, 99,000 bp), CQS_1a#0 (4, 59,000 bp) and BPK#1 (1, 17,000 bp); also BPK#1 S. kudriavzevii 24,000 bp and S. eubayanus 15,000 bp, HLJ1#0 S. eubayanus 14,000 bp, all four with mean best score 0.58 to 0.75 and no S. cerevisiae target (`results/introgression/summary.tsv`, `segments.*.tsv`).

## Reruns (2026-12-21, user go)

- `02-rulec.sh` (lambda01): introgression with the main-text rule (c) of 2026-12-12 (impg untangle -w 100 -n 0 per S. cerevisiae haplotype, then `introgression/17-opt-grid.py --dump clade,jaccard,best,none,0.0,0,0`, as `62-ladder.sh`), and AIS scored for both rules with `introgression/58-ais-score.py` on the published AIS truth (`results/rulec/*.ais.score.tsv`).
  AIS: rule (c) 1,331,880 of 1,407,487 bp (0.9463), 45,300 bp false interior and 9,034 bp false within 30 kb of an end; step 07 rule 1,368,280 (0.9721), 0 and 0.
  S. paradoxus: rule (c) 1,276 segments, 619,462 bp, in all 43 haplotypes (5 segments of at least 10 kb, 74,500 bp; most in CPA_1a#0 209,100 bp and CQS_1a#0 175,211 bp); step 07 rule 13 segments, 175,000 bp, in 3 haplotypes (`results/rulec/rulec.kept.tsv`, `step07.kept.tsv`).
- `SUB=sub43 y3-align.sh` (octopus05 none, octopus09 giant:0.99 then tree:5:2:0.05): Y3 with every set rerun on the 43 S. cerevisiae haplotypes (sub43.fa, 1,147 contigs, 512,296,797 bp, sha256 400815125add).
  Unique-bp recall against all pairs of the same 43 (`results/y3-sub43.recall.unique.tsv`): 5 nearest 0.1695, 0.9826, 0.9926; 2 nearest 0.0731, 0.8317, 0.9703 at depth 1, 2, 3. Without outgroups the giant:0.99 set has 232 ordered haplotype pairs and no S. eubayanus hub.
- User decision 2026-12-21: the main text keeps rule (c) of 2026-12-12 (173 of 173 confirmed D'Angiolo 2020 intervals found, `experiments/introgression`); the step 07 rule serves only panel d of `sub48.png`, for segments of at least 10 kb (6 haplotypes).
