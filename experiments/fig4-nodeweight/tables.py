#!/usr/bin/env python3
"""Fig. 4a-b old vs new: one row per sample. Both-correct bp fraction (truth of the draft Fig. 4, score12nd) for the draft (impg a39d01a,
analysis/yeast12nd, hapseeds/figures-run/data), impg 22ea631 --node-weight none and sqrt-idf (run.sh), the prototype variants a, b, ab
(variants.sh); no-call bp; genotype-infer wall s and peak RSS (lambda01, 32 threads, cores 64-127).
Usage: tables.py DATA_DIR DRAFT_SUMMARY.tsv > fig4.compare.tsv"""
import csv, sys
D, draft = sys.argv[1:3]
rd = lambda p: {r['sample']: r for r in csv.DictReader(open(p), delimiter='\t')}
def nocall_bp(p):
    n = {}
    for r in csv.DictReader(open(p), delimiter='\t'):
        n[r['sample']] = n.get(r['sample'], 0) + (int(r['window_bp']) if r['status'] == 'no_call' else 0)
    return n
steps = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(f'{D}/steps.tsv')}
old, none, idf = rd(draft), rd(f'{D}/none/score12nd/summary.tsv'), rd(f'{D}/sqrt-idf/score12nd/summary.tsv')
var = {n: rd(f'{D}/variants/{n}/summary.tsv') for n in ('0', 'a', 'b', 'ab')}
ncn, nci = nocall_bp(f'{D}/none/score12nd/windows.tsv'), nocall_bp(f'{D}/sqrt-idf/score12nd/windows.tsv')
cols = ['sample', 'scored_bp', 'both_frac_draft_a39d01a', 'both_frac_22ea631_none', 'both_frac_22ea631_sqrt-idf', 'both_frac_proto_0', 'both_frac_proto_a',
        'both_frac_proto_b', 'both_frac_proto_ab', 'no_call_windows_none', 'no_call_windows_sqrt-idf', 'no_call_bp_none', 'no_call_bp_sqrt-idf',
        'infer_wall_s_none', 'infer_wall_s_sqrt-idf', 'infer_rss_kib_none', 'infer_rss_kib_sqrt-idf']
print('\t'.join(cols))
for s in none:
    if not (old[s]['scored_bp'] == none[s]['scored_bp'] == idf[s]['scored_bp']): sys.exit(f'{s}: scored bp differ between runs')
    sn, si = steps[f'genotype.{s}.infer.none'], steps[f'genotype.{s}.infer.sqrt-idf']
    print('\t'.join(map(str, [s, none[s]['scored_bp'], old[s]['both_correct_bp_fraction'], none[s]['both_correct_bp_fraction'], idf[s]['both_correct_bp_fraction']]
                    + [var[n][s]['both_correct_bp_fraction'] for n in ('0', 'a', 'b', 'ab')]
                    + [none[s]['no_call'], idf[s]['no_call'], ncn[s], nci[s], sn[2], si[2], sn[5], si[5]])))
