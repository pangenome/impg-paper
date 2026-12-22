# TPA and .1aln: realign only the two border segments when no CIGAR is needed

impg branch `feat/tpa-edge-projection` (15d7f64, on top of `feat/tpa-record-offsets`). Reference: the full CIGAR build (`impg-tpaoff`, 33fca0d). The equality runs used 0dd52c1, whose non-test code equals 15d7f64.

- HPRC, 466 TPA, 400 regions of 10 kb to 10 Mb, one BED row per alignment (`05-equal.sh`, `equal.hprc.tsv`): 400 of 400 outputs identical, 2,962,658 rows.
- yeast12, FastGA and wfmash alignments, each as TPA and .1aln (`06-yeast12.sh`, `yeast12.main.txt`, `07-commands.sh`, `yeast12.commands.tsv`, `09-gfa.sh`): every output identical for query (bed, transitive BFS and DFS, bedpe, paf, fasta, maf, gfa, identity filter), partition, refine, similarity, untangle, depth and stats.
- `depth --use-BFS` panics in both builds with TPA and .1aln (no sequence index passed), so it is not compared. The gfa rows of `yeast12.commands.tsv` failed in both builds (no FastGA beside the binary), `09-gfa.sh` repeats them with the poa engine: 8 of 8 identical.
- Border-only: query (bed, fasta, maf, gfa), similarity, partition, transitive refine, the cut-point step of untangle.
- Full CIGAR: paf, bedpe (gi and bi), `--min-result-identity`, untangle scoring, direct refine. Direct refine caches full CIGARs for up to thousands of flank pairs: borders per pair gave the same regions but were slower (`08-refine.sh`: y12.fastga.tpa, 20 regions, 4.65 against 52.21 s).
- Times on HPRC, medians of full, border-only and approximate (`10-time.sh`, `time.hprc.tsv`): 10000 bp (10 regions) 1.98, 2.05, 0.10 s; 100000 bp (10 regions) 3.10, 2.91, 0.09 s; 1000000 bp (10 regions) 12.58, 4.61, 0.10 s; 10000000 bp (3 regions) 109.27, 6.96, 0.18 s.

Before the implementation, `01-edge-queries.sh`, `02-compare.py` and `03-explain.py` simulated it with exact 200 bp queries at both region ends: 840,875 of 841,472 borders equal to exact, the 597 others were pairing errors of the script, approximate 512,742.

Why border-only still grows with the region (`11-cuts.sh`, `cuts.hprc.tsv`, `12-segments.sh`): the region cuts about 1,000 alignment ends at every size, but the segments are long (median of the mean segment 47 to 87 kb, except 15 kb in 1000000_008), a 10 kb region usually falls in one segment (448 of 515 alignments) and a longer one needs two, and alignments that lie inside the region are realigned at both ends although the file already stores those ends (10000000_000: 3,936 of 4,968 alignments, 8,073 segments aligned, 1,032 cut ends). Reading index and tracepoints alone (`--approximate`) takes 0.29 s of 9.21 s there. Decompression and alignment were not timed apart (no perf on octopus09).
