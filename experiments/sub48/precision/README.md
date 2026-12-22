# Precision per transitive depth

Question: how much of what impg projects through 1, 2 or 3 alignments is homologous to the queried region?
Input: the BED outputs of the recall runs (`../y3-align.sh`, wfmash alignments, impg 9d150ec): 128 S288C#0 tiles of up to 100 kb, on 43 S. cerevisiae haplotypes (sub43) and on 48 haplotypes with 5 outgroups (sub48).
Method: we align every projected base directly to its own tile with minimap2 2.28 (`-x asm20 -k 13 -w 5 -P -c`, all chains), independent of the alignments impg used. Precision is the share of projected bases with such an alignment. Control: the same bases against the tile 64 places further, 0.0028 to 0.0065 aligned (sub43).
Limit: a base without a direct alignment can still be homologous but too diverged or too short for minimap2. All pairs at depth 1, where wfmash aligned the pair directly, gives 0.9923, so about 0.8% of missing alignments is the floor. The outgroups have a lower floor (S. paradoxus 0.9265 at depth 1).

## Results (sub43, `precision.sub43.tsv`)

| pairs aligned | depth 1 | depth 2 | depth 3 |
|---|---|---|---|
| all | 0.9923 | 0.9658 | 0.8893 |
| 5 nearest (tree:5:2:0.05) | 0.9922 | 0.9874 | 0.9677 |
| 2 nearest (giant:0.99) | 0.9920 | 0.9915 | 0.9857 |

- Of the 69.7 Mb that depth 3 adds with all pairs, 0.3236 aligns to the tile. Recall (`../results/y3-sub43.recall.unique.tsv`) counts each target base once over all tiles, precision counts it once per tile.
- `where.sub43.tsv`: with all pairs at depth 3, the 34 tiles within 30 kb of a chromosome end hold 0.7060 of the unaligned bases (precision 0.7529), the 94 other tiles 0.2940 (precision 0.9524). 15 tiles hold half of them.
- `causes.sub43.txt`: 0.1456 of the unaligned bases (runs of at least 100 bp) align to a Ty gene with 2 kb flanks, so Ty copies are not the main cause.
- sub48: 0.9881, 0.9604, 0.8755 for all pairs, 0.9951, 0.9866, 0.9678 for the 5 nearest (`precision.sub48.tsv`, also per species).

Scripts: `01-align.sh` (with `01-pieces.py`), `02-score.py`, `03-causes.sh` (with `ty.bed`), `04-where.py`. Runs on octopus05 (sub43) and octopus06 (sub48), /scratch/guarracino/tmp/impg-paper/precision.
