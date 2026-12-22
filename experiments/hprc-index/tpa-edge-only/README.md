# TPA and .1aln: realign only the ends that the region cuts when no CIGAR is needed

impg PR #467, ad6d792. An alignment end inside the region is read from the file, an end that the region cuts needs its segment realigned. Reference: the full CIGAR build (`impg-tpaoff`, 33fca0d). The equality tables here are of ad6d792 (`impg-tpaedge4`).

- HPRC, 466 TPA, 400 regions of 10 kb to 10 Mb, one BED row per alignment (`05-equal.sh`, `equal.hprc.tsv`): 400 of 400 outputs identical, 2,962,658 rows.
- yeast12, FastGA and wfmash alignments, each as TPA and .1aln (`06-yeast12.sh`, `yeast12.main.txt`, `07-commands.sh`, `yeast12.commands.tsv`, `09-gfa.sh`): every output identical for query (bed, transitive BFS and DFS, bedpe, paf, fasta, maf, gfa, identity filter), partition, refine, similarity, untangle, depth and stats.
- `depth --use-BFS` panics in both builds with TPA and .1aln (no sequence index passed), so it is not compared. The gfa rows of `yeast12.commands.tsv` failed in both builds (the copied binaries did not find the FastGA tools, last ALNtoPAF), `09-gfa.sh` repeats them with the poa engine: 8 of 8 identical.
- Border-only: query (bed, fasta, maf, gfa), similarity, partition, transitive refine, the cut-point step of untangle.
- Full CIGAR: paf, bedpe (gi and bi), `--min-result-identity`, untangle scoring, direct refine. Direct refine caches full CIGARs for up to thousands of flank pairs: borders per pair gave the same regions but were slower (`08-refine.sh`: y12.fastga.tpa, 20 regions, 4.65 against 52.21 s).
- Times on HPRC, medians of full, border-only and approximate (`10-time.sh`, `time.hprc.tsv`): 10000 bp (10 regions) 1.98, 2.05, 0.10 s; 100000 bp (10 regions) 3.10, 2.91, 0.09 s; 1000000 bp (10 regions) 12.58, 4.61, 0.10 s; 10000000 bp (3 regions) 109.27, 6.96, 0.18 s.

Before the implementation, `01-edge-queries.sh`, `02-compare.py` and `03-explain.py` simulated it with exact 200 bp queries at both region ends: 840,875 of 841,472 borders equal to exact, the 597 others were pairing errors of the script, approximate 512,742.
- The first version (15d7f64, `impg-tpaedge3`) always realigned both border segments. Medians, first version and ad6d792 (`13-time-cut.sh`, `time.cut.tsv`): 10000 bp (10 regions) 2.12 and 1.95 s; 100000 bp (10 regions) 2.91 and 2.70 s; 1000000 bp (10 regions) 4.52 and 3.22 s; 10000000 bp (10 regions) 10.36 and 3.43 s. The times in `time.hprc.tsv` are of the first version.

Why the first version grew with the region (`11-cuts.sh`, `cuts.hprc.tsv`, `12-segments.sh`): the region cuts about 1,000 alignment ends at every size, but the segments are long (median of the mean segment 47 to 87 kb, except 15 kb in 1000000_008), a 10 kb region usually falls in one segment (448 of 515 alignments) and a longer one needs two, and alignments that lie inside the region are realigned at both ends although the file already stores those ends (10000000_000: 3,936 of 4,968 alignments, 8,073 segments aligned, 1,032 cut ends). Reading index and tracepoints alone (`--approximate`) takes 0.29 s of 9.21 s there. Decompression and alignment were not timed apart (no perf on octopus09).

## Every tracepoint type (2026-12-22)

The HPRC files are EB-TP (edit-bounded, at most 128 edits per segment, 466 of 466) and the two yeast12 files EB-TP with 32, so the tests above did not cover DB-TP (diagonal-bounded) and FL-TP (fixed length, FastGA).
14-mktpa.rs writes the yeast12 FastGA PAF as EB-TP and DB-TP (32, each as standard, variable and mixed) and FL-TP (100, with and without differences). 14-tracepoint-types.sh compares border-only (impg 3004c0d) with the full CIGAR (33fca0d) on 128 tiles of 100 kb (a) and 1,224 windows of 777 bp (b), one hop and `-x`: 32 comparisons, 1,353,576 rows, 0 different (`yeast12.tptypes.tsv`).
The rows equal to the PAF are 97.9% to 99.9%, the same count for full and border-only: a segment realigned with WFA can place an indel elsewhere than the PAF.
On 777 bp windows border-only does not save time (EB-TP 1.39 and 1.16 s, DB-TP 9.78 and 10.36 s user), because both borders fall in few segments. DB-TP segments cost more to realign.
14-long-indels.rs (temporary test of impg 3004c0d): one indel of 90, 150 or 300 bp, both strands, three regions, TPA against PAF. EB-TP and DB-TP (standard, variable, mixed) 216 of 216 equal. FL-TP 28 of 36 equal, the other 8 give the same positions in two rows, because FL-TP splits the alignment at an indel longer than 100 bp.
