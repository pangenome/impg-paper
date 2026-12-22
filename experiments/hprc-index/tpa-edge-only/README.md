# TPA projection that aligns only the first and last tracepoint segment

Question: does it give the borders of the exact projection? Simulated, no impg code changed: exact 200 bp queries at the two ends of the 400 HPRC regions (`01-edge-queries.sh`), compared with the approximate and exact outputs of `../tpa-offsets` (`02-compare.py`, `borders.tsv`).

- Same border as exact: edge-only 840,875 of 841,472, approximate 512,742 of 841,472.
- All 597 edge-only differences are errors of the simulation (`03-explain.py`, `explain.txt`): the approximate border was already the exact one, and `02-compare.py` replaced it with an end-query border of another alignment of the same sequence within 300 bp. 841,628 of all 841,634 exact borders are among the end-query borders or untouched alignment ends, and the other 6 (region 10000000_054) appear with 1,000 bp end queries.
- 81 exact rows of 10 Mb regions have no pair, because the approximate run merged them differently at `-d 10000`.
- Not tested: a real implementation, its time, `.1aln` input.
