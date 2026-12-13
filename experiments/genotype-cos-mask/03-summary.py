#!/usr/bin/env python3
"""Score A v2 of yeast attempts: per sample, both_correct bp over all scorable bp of the 1,053 all-gene regions (a region
is scorable when both true haplotypes have a homologous interval, genotype-genes placeholder scoring; a no-call counts as
wrong). Target = mean v2 over the 8 tuned samples; holdout = sra.AIS. Also the mask statistics of masks.tsv.
Usage: 03-summary.py NAME=DIR ...   (DIR/A/windows.tsv from 01-yeast.sh or 02-yeast-cosigt.sh); writes DIR/summary.tsv, prints rows."""
import collections, csv, os, sys
GG = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-genes'
SAMPLES = 'sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30'.split()
TUNED = [s for s in SAMPLES if s != 'sra.AIS']
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
scorable = collections.defaultdict(dict)
for r in rd(f'{GG}/score/all/A.placeholder/windows.tsv'):
    if r['status'] != 'true_haplotype_absent': scorable[r['sample']][r['window']] = int(r['window_bp'])
print('name\t' + '\t'.join(SAMPLES) + '\ttuned_mean_8\tholdout_sra.AIS\tcalls_masked\tcalls_no_separating_left\tguard_rows\tmedian_masked_frac')
for a in sys.argv[1:]:
    name, d = a.split('=', 1)
    win = {(r['sample'], r['window']): r['status'] for r in rd(f'{d}/A/windows.tsv')}
    v2 = {s: sum(bp for w, bp in scorable[s].items() if win.get((s, w)) == 'both_correct') / sum(scorable[s].values()) for s in SAMPLES}
    tm = sum(v2[s] for s in TUNED) / len(TUNED)
    ms = '-\t-\t-\t-'
    if os.path.exists(f'{d}/masks.tsv'):
        rows = [l.rstrip('\n').split('\t') for l in open(f'{d}/masks.tsv')]
        m = [r for r in rows if r[2] == 'EXPMASK']; g = sum(r[2] == 'EXPMASK_GUARD' for r in rows)
        fr = sorted(int(r[5]) / int(r[4]) for r in m) if m else []
        ms = f"{sum(int(r[5]) > 0 for r in m)}\t{sum(int(r[6]) > 0 and int(r[7]) == 0 for r in m)}\t{g}\t{fr[len(fr) // 2] if fr else float('nan'):.4f}"
    row = f"{name}\t" + '\t'.join(f'{v2[s]:.4f}' for s in SAMPLES) + f"\t{tm:.4f}\t{v2['sra.AIS']:.4f}\t{ms}"
    print(row)
    with open(f'{d}/summary.tsv', 'w') as o: o.write(row + '\n')
