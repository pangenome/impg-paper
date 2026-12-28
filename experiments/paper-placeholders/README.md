# paper-placeholders: numbers for the draft placeholders Y3, Y4, Y7, Y8

## Y4: variants by type (Fig. 3d, 3e)
`y4-run.sh` (octopus07) runs `y4-types.py` on the Fig. 3 VCFs of experiments/fig3-impg-main: the chrV strict VCFs after `vcfbub -l 0 -a 10000` and vcfwave (impg 69a9964 and PGGB, commits a023a1f, e7af3b9), and the 5 region VCFs of Fig. 3e (raw gfa2vcf, impg 71b79f3 with `-d 25k`).
Counts are unique (POS, REF, ALT) alleles. Types as indel-concordance/compare.py, with its `other` split into mnp (same length > 1) and complex; `_gt50` = length change > 50 bp.
The chrV rows equal strict.tsv (strict all, snv, indel, indel_>50, other = mnp + complex) of experiments/figures/data/yeast12nd/graph/chrV/strict/, and the region rows equal region/regions.tsv of the same folder (snv, and indel + other), except CUP1, where regions.tsv counts one allele twice (1,690 against 1,689).
Table: tables/y4.types.tsv (2026-12-27). The run log is octopus:/moosefs/guarracino/tmp/impg-paper/d25k-fig2and3/y4/y4-run.log (*.log is gitignored).

## Y3: bp recall of sparse wfmash sets against all pairs, per transitive depth (Supp. Fig. S1c)
`y3-align.sh SPARSIFY THREADS` (octopus06 none, octopus07 giant:0.99, octopus10 tree:5:2:0.05, 46 threads, impg 9d150ec with the wfmash of the 69a9964 build, same Cargo.lock apart from gfasort) aligns scrap135-outgroups.fa (sha256 2dd851a6ae7b) as yeast235/02-align.sh, indexes the PAF, and projects the 128 100-kb tiles of S288C#0 (nuclear) with `impg query -b tiles.bed -d 0 -x -m 1,2,3 -o bed`, as yeast235/05-region.sh.
`y3-recall.py W` computes the recall as yeast235/region_summary.py: union of projected bp per (tile, target sequence), S288C#0 excluded, against wfmash all pairs at the same depth.
Check against a known answer: on the yeast12nd tile BEDs of lambda01 analysis/yeast12nd/region, y3-recall.py gives the 9 wfmash rows of its recall.tsv exactly (giant:0.99 0.3881, 0.7173, 0.9207; tree:5:2:0.05 1.0000, 0.9948, 0.9895).
Work directory: octopus:/moosefs/guarracino/tmp/impg-paper/paper-placeholders (input FASTA copy, deps-lib with the libraries of the octopus01-built wfmash).

## Y7, Y8: conservation and PHRs (Fig. 5)
`y78-summary.py FIG5_DIR PREFIX` reads the step 07 outputs of the scrap135-outgroups paper run (experiments/scrap135-run, lambda01 yeast235/analysis/scrap135-outgroups/fig5/fastga.none.paf, the Fig. 5 alignment set): `depth.tsv` of `yeast235/depth_classes.sh` (`impg depth -b` on every sequence, bp per number of samples with a homolog; classes all = N samples, most = more than N/2, few = at most N/10, private = 1) and the PHR calls of phr_count.py (sequence ends with a PHR, lengths, per chromosome arm with partner chromosomes).
Checked on yeast12nd: 1 of 600 sequence ends carries a PHR (CIH#1#chrXI_3 qarm, 10,000 bp, with chrIII), as the Fig. 5b placeholder of plot_figures.py says.

## scrap135, stopped 2026-12-21
The user said to ignore scrap135 for now, so we stopped the wfmash all-pairs job on 2026-12-21 at about 16:35 CET (octopus06, process group 369, `y3-align.sh none 46`). wfmash had aligned 14.1% after 2 h 32 min and gave about 15.4 h more. No recall was computed, because the all-pairs baseline does not exist. Y3, Y7 and Y8 move to experiments/sub48 (another agent).
Finished outputs, kept in octopus:/moosefs/guarracino/tmp/impg-paper/paper-placeholders (impg 9d150ec, wfmash of the 69a9964 build, 46 threads, scrap135-outgroups.fa sha256 2dd851a6ae7b):
| set | host | align wall s | PAF records | PAF bytes | haplotype pairs (ordered) | tile rows -m 1 / 2 / 3 | tile bp -m 1 / 2 / 3 |
|---|---|---|---|---|---|---|---|
| giant:0.99 (giant_0.99/) | octopus07 | 2,557 | 29,245 | 398,488,530 | 1,083 | 923 / 3,795 / 13,166 | 83,415,411 / 291,542,779 / 928,188,099 |
| tree:5:2:0.05 (tree_5_2_0.05/) | octopus10 | 8,693 | 106,557 | 1,771,013,881 | 3,310 | 1,927 / 18,756 / 31,166 | 151,582,915 / 1,366,893,415 / 2,005,852,025 |
Each directory holds aln/alignments.paf, aln.impg, tiles.bed (128 tiles, 12,157,149 bp), tiles.x.m{1,2,3}.bed, time.tsv and logs. none/ holds only the partial align.log. The temporary directory octopus06:/scratch/guarracino/tmp/impg-paper/paper-placeholders/none is still there.
