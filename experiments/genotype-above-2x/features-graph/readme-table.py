#!/usr/bin/env python3
"""Writes the sections "Proof" and "State and jobs" of the graph part of feat/README.md from the tables in graph-run/proof (tests with all regions only)."""
import os
F = '/moosefs/guarracino/impg-paper/genotype-above-2x/feat'; R = f'{F}/graph-run/proof'; f = f'{F}/README.md'; s = open(f).read(); T = ['cmrg-hprc', 'cmrg-5X', 'cmrg-2X', 'cmrg-1X', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-new', 'sv-hgsvc']; n = lambda x: f'{int(x):,}'
rows, reads = [], []
for a in ('impgd', 'impgw'):
    for t in T:
        if not os.path.exists(f'{R}/{a}.{t}.readcheck.tsv'): continue
        r = [dict(zip(h, l.rstrip('\n').split('\t'))) for h in [open(f'{R}/{a}.{t}.tsv').readline().rstrip('\n').split('\t')] for l in list(open(f'{R}/{a}.{t}.tsv'))[1:]]
        if len(r) != 3 or int(r[0]['regions']) != (326 if t.startswith('cmrg') else 265): continue
        c = list(open(f'{R}/{a}.{t}.readcheck.tsv')); q = dict(zip(c[0].rstrip('\n').split('\t'), c[1].rstrip('\n').split('\t'))); g = r[0]; N = g['sample_regions']
        assert all(g[k] == N for k in ('nodes_equal_to_the_bit', 'gaf_records_equal', 'read_edges_equal', 'used_edges_equal', 'mask_equal', 'stored_pair_first_or_tied')), (a, t)
        assert q['features_with_reads_in_one_file_only'] == '0' and float(q['largest_relative_difference_of_X']) < 6e-8, (a, t)
        rows.append(f"| {a} | {t} | {n(g['same_pair'])} of {n(N)} | {n(g['high_stored'])} | {n(g['high_rebuilt'])} | {n(r[1]['high_rebuilt'])} | {n(r[2]['high_rebuilt'])} | {n(g['haplotypes'].split('/')[0])} | {float(g['largest_difference_of_the_cosine']):.1e} | {n(q['alignments_of_reads'])} |")
new = f"""## Proof

For every person and region of a test we compared the new files with the stored runs: number of GAF records, number of different edges in the reads, number of used edges with reads, masked nodes, used features, and node pack to the last bit. All are equal in every pair of person and region of the tests below.
The table has the pair with the highest score of the npz against the stored call, and the haplotypes with QV over 33 from scripts/harness.py. The paper leaves out some pairs of person and region, for example 64 of 12,388 at 30X, so the haplotypes are 24,648.

| input | test | same pair as the stored call | over 33, stored | over 33, from the npz | on tune | on hold | haplotypes | largest difference of the cosine | lines of the read files |
|---|---|---|---|---|---|---|---|---|---|
""" + '\n'.join(rows) + """

The difference of the cosine comes from X in float32: with X in float64, from the read files, the 24 calls with the largest difference of each test differ by less than 5e-10, the rounding of the 9 decimals of the stored table (graph-run/proof/float64.tsv).
X rebuilt from the read files differs from the npz by at most 6e-8 of its value in each of these tests, and no feature has reads in only one of the two.
The numbers of tune and hold are those of impg as it is, we tried no new rule on them.

## State and jobs

graph-run/done/INPUT.TEST.npz.done = all regions of the test are ready, INPUT.TEST.proof.done = its proof has run, look at graph-run/proof/INPUT.TEST.tsv and INPUT.TEST.readcheck.tsv. INPUT.PANEL.PART.done has the exit code of each part (0 = good). The runner makes the npz of a region only when all its people are ready.
Ready and proven on 27 December at 15:50 CET: the tests of the table. Slurm job 3003572_1 on tux09 (parts in scripts/queue.cmrg) and job 3003620_1 on octopus08 (scripts/queue.sv), 48 processors each, share the rest through graph-run/claim: FastGA for sv-hprc, sv-new and sv-hgsvc, then wfmash for cmrg-hgsvc, cmrg-new, sv-hprc, sv-new and sv-hgsvc.
Expected end, from the speed of the first hours: FastGA for sv-hprc and sv-new 27 December about 18:15 CET, FastGA for sv-hgsvc about 22:30 CET, wfmash for the five tests 28 December about 08:00 CET.
Checks before these runs: every graph has the features of its mask file, and one region of each input and test that had not started gave the packs of the stored runs to the last bit for all its people.
To do a failed part again: remove its folder in graph-run/claim and run `bash feat-graph.sh submit cmrg 1 48 300 -p tux,workers`, finished regions are skipped.
"""
i = s.index('## Proof (FastGA, four CMRG tests)') if '## Proof (FastGA, four CMRG tests)' in s else s.index('## Proof\n'); j = s.index('<!-- graph section: end -->'); assert i < j
open(f, 'w').write(s[:i] + new + s[j:]); print('\n'.join(rows))
