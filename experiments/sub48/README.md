# sub48: the analyses that waited on scrap135, on 48 haplotypes

User decision 2026-12-21: ignore scrap135 for now and run every analysis that waited on it on the intermediate set sub48.
sub48 holds 48 haplotypes of 47 strains (43 S. cerevisiae, 3 S. paradoxus, 1 S. eubayanus, 1 S. kudriavzevii), 1,234 contigs, 572,101,780 bp, built by `experiments/fastga-tempdisk/00-subset.sh` from scrap135-outgroups.fa (list in `experiments/fastga-tempdisk/results/sub48.haplotypes.tsv`, sha256 of sub48.fa bb2eb0fb927e).
Every step uses impg main 9d150ec and the current `impg align` default (FastGA -H -f2, then 1:1 filtering).

## Scripts

- `01-run.sh` (lambda01, cores 96-127 and 192-255, 32 threads, in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/sub48`): copies the sub48 input and the PAF of the fastga-tempdisk `new` run (same impg, exit 0, 770 s wall, `experiments/fastga-tempdisk/results/runs.tsv`), checks both byte for byte, runs `yeast235/scripts` from a copy pointed at this directory, indexes the PAF, and runs step 07 (`07-fig5.sh`) unchanged: `impg depth`, PHRs (`impg untangle` -w 5000 + `phr_count.py`, 2026 window rule) and introgression (`impg untangle` -w 1k per S. cerevisiae haplotype + `introgression_call.py`, margin 0.1, bridge 5 kb, segments of at least 10 kb).
  Only `fastga.none.paf` is indexed, the Fig. 5 set; the scrap135 plan also ran 07 on the same alignments in 1ALN and TPA.
- `y3-align.sh SPARSIFY THREADS` (octopus05 none, octopus09 giant:0.99, octopus08 tree:5:2:0.05, 46 threads): `experiments/paper-placeholders/y3-align.sh` with only the input (sub48.fa) and the work directories changed: wfmash alignments of one sparsification strategy, index, and the 128 100-kb tiles of S288C#0 projected at transitive depth 1, 2, 3.
- `collect.sh` (laptop): copies the tables into `results/`, runs `paper-placeholders/y3-recall.py` (Y3) and `paper-placeholders/y78-summary.py` (Y7, Y8), and draws `sub48.png` and `sub48.pdf` with `plot.py`.

## Results

- Y7, conservation (`results/sub48.y7.classes.tsv`, `results/sub48.y7.depth.tsv`).
- Y8, PHRs (`results/sub48.y8.phr.tsv`, `results/sub48.y8.arms.tsv`, calls in `results/phr.tsv`).
- Y3, recall of sparse wfmash sets against wfmash all pairs (`results/y3.recall.tsv`).
- Introgression (`results/introgression/`): AIS positive control in `positive_control.tsv`, kept calls per haplotype in `summary.tsv`, every segment in `segments.fastga.none.paf.*.tsv`.
  No Alpechin haplotype (AHL, AIE, AVB, CPG_1a) is in sub48, so the D'Angiolo 2020 truth cannot be scored here.
- Costs: `results/steps.tsv` (lambda01 steps, 8th column the impg commit), `results/y3/*/time.tsv` (octopus, wall s).

## Numbers (2026-12-21)

- Y7: 407,675,962 of 572,353,756 pangenome bp (0.7123) have a homolog in all 47 samples, 117,773,916 (0.2058) in 24 to 46, 35,627,725 (0.0622) in at most 4, 23,762,934 (0.0415) in 1 (`results/sub48.y7.classes.tsv`).
- Y8: 130 of 2,394 sequence ends carry a PHR, in 43 of 48 haplotypes, 5 to 55 kb, median 20 kb; most on the left ends of chrVI (20), chrXV (19), chrXVI (19) and chrX (18) (`results/sub48.y8.phr.tsv`, `results/sub48.y8.arms.tsv`).
- Y3: bp recall of the 5-nearest tree set (tree:5:2:0.05) 0.1813, 0.8821, 0.8524 at depth 1, 2, 3; of the giant:0.99 set 0.0464, 0.0453, 0.0400 (`results/y3.recall.tsv`).
  Cause of the giant:0.99 values: its 246 ordered haplotype pairs form a star around the S. eubayanus haplotype CL216#0 (46 of 47 partners), and the CL216#0 alignments hold 110 records, 4,965,136 bp of blocks (S288C#0 to CL216#0 44,496 bp), so projection through the hub reaches 47 haplotypes by depth 3 but only 25,352,398 bp (measured on octopus01:/moosefs/guarracino/tmp/impg-paper/sub48-y3/giant_0.99/aln/alignments.paf).
- Introgression: AIS positive control 275,000 of 285,396 bp (AIS#2 chrVI), 1,053,000 of 1,082,781 (AIS#2 chrVII), 45,000 of 46,370 (AIS#1 chrIV) called S. kudriavzevii, 0 bp outside (`results/introgression/positive_control.tsv`).
  S. paradoxus: 13 segments, 175,000 bp, in CPA_1a#0 (8, 99,000 bp), CQS_1a#0 (4, 59,000 bp) and BPK#1 (1, 17,000 bp); also BPK#1 S. kudriavzevii 24,000 bp and S. eubayanus 15,000 bp, HLJ1#0 S. eubayanus 14,000 bp, all four with mean best score 0.58 to 0.75 and no S. cerevisiae target (`results/introgression/summary.tsv`, `segments.*.tsv`).
