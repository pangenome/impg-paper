#!/usr/bin/env python3
"""sub48 figure from the tables in results/: a samples with a homolog (Y7, impg depth), b sequence ends with a PHR per chromosome
arm (Y8), c bp recall of sparse wfmash sets against all pairs per transitive depth (Y3), d introgressed bp per S. cerevisiae
haplotype by donor species (step 07 caller). Usage: plot.py RESULTS_DIR OUT_PREFIX   (writes OUT_PREFIX.png and .pdf)"""
import csv, re, sys, time
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
def log(m): print(f"[{time.strftime('%F %T %Z')}] plot: {m}", file=sys.stderr, flush=True)
def tsv(p): return list(csv.DictReader(open(p), delimiter='\t'))
R, OUT = sys.argv[1:3]
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
ROMAN = ['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI']
COL = {'Sk': '#d95f02', 'Sp': '#1b9e77', 'Seub': '#7570b3'}
NAME = {'Sk': 'S. kudriavzevii', 'Sp': 'S. paradoxus', 'Seub': 'S. eubayanus'}
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), gridspec_kw={'hspace': 0.75, 'wspace': 0.35})
# a: Y7
ax = axs[0, 0]
dep = tsv(f'{R}/sub48.y7.depth.tsv'); N = int(tsv(f'{R}/sub48.y7.classes.tsv')[0]['samples'])
ax.bar([int(r['depth']) for r in dep], [int(r['bp']) / 1e6 for r in dep], color='#7f8c99', width=0.8)
ax.set_xlabel(f'samples with a homolog (of {N})'); ax.set_ylabel('Mb, every base once'); ax.set_yscale('log')
ax.set_title('a  conservation (impg depth)', loc='left', weight='bold')
log(f"a: {len(dep)} depth bins, depth {N} {dep[-1]['bp']} bp")
# b: Y8
ax = axs[0, 1]
arms = {(r['chrom'], r['arm']): int(r['ends_with_phr']) for r in tsv(f'{R}/sub48.y8.arms.tsv')}
xs = [f'chr{c}' for c in ROMAN]
for k, (a, lab, c) in enumerate((('parm', 'left end', '#4c78a8'), ('qarm', 'right end', '#f58518'))):
    ax.bar([i + (k - 0.5) * 0.4 for i in range(16)], [arms.get((x, a), 0) for x in xs], width=0.4, color=c, label=lab)
ax.set_xticks(range(16)); ax.set_xticklabels(ROMAN, rotation=90); ax.set_xlabel('chromosome'); ax.set_ylabel('sequence ends with a PHR')
ax.set_ylim(0, 25); ax.legend(frameon=False, ncol=2, loc='upper left'); ax.set_title('b  PHRs at chromosome ends', loc='left', weight='bold')
s = tsv(f'{R}/sub48.y8.phr.tsv')[0]
log(f"b: {s['ends_with_phr']} of {s['ends']} ends; arms outside chrI-XVI with a PHR: {[k for k, v in arms.items() if v and k[0] not in xs]}")
# c: Y3
ax = axs[1, 0]
rec = tsv(f'{R}/y3.recall.unique.tsv')
for s_, lab, c in (('none', 'all pairs', '#555555'), ('tree_5_2_0.05', 'sparse, 5 nearest', '#1b9e77'), ('giant_0.99', 'sparse, 2 nearest', '#d95f02')):
    p = sorted((int(r['max_depth']), float(r['recall'])) for r in rec if r['set'] == s_)
    ax.plot([x for x, _ in p], [y for _, y in p], marker='o', markersize=3, color=c, label=lab)
    log(f'c {s_}: ' + ', '.join(f'{x}:{y}' for x, y in p))
ax.set_xticks([1, 2, 3]); ax.set_xlabel('transitive depth (hops)'); ax.set_ylabel('bp recall vs all pairs'); ax.set_ylim(0, 1.05)
ax.legend(frameon=False, loc='lower right'); ax.set_title('c  sparse alignment sets (wfmash)', loc='left', weight='bold')
# d: introgression
ax = axs[1, 1]
summ = [r for r in tsv(f'{R}/introgression/summary.tsv') if int(r['bp']) > 0]
low = [0] * len(summ)
for d in ('Sk', 'Sp', 'Seub'):
    v = [int(r[f'{d}_bp']) / 1e3 for r in summ]
    ax.barh(range(len(summ)), v, left=low, color=COL[d], label=NAME[d]); low = [a + b for a, b in zip(low, v)]
ax.set_yticks(range(len(summ))); ax.set_yticklabels([r['query'] for r in summ]); ax.invert_yaxis(); ax.set_xlim(0, max(low) * 1.1)
for i, v in enumerate(low): ax.text(v + max(low) * 0.01, i, f'{v:,.0f}', va='center', fontsize=7)
ax.set_xlabel('called bp (kb)'); ax.legend(frameon=False, loc='lower right')
ax.set_title(f"d  introgressions, {len(summ)} of {len(tsv(f'{R}/introgression/summary.tsv'))} haplotypes", loc='left', weight='bold')
log('d: ' + '; '.join(f"{r['query']} {r['bp']}" for r in summ))
for e in ('png', 'pdf'): fig.savefig(f'{OUT}.{e}', dpi=200, bbox_inches='tight')
log(f'wrote {OUT}.png, {OUT}.pdf')
