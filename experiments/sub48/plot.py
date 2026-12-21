#!/usr/bin/env python3
"""sub48 figure from the tables in results/: a samples with a homolog (Y7, impg depth), b sequence ends with a PHR per chromosome
arm (Y8), c bp recall of sparse wfmash sets against all pairs per transitive depth (Y3, 43 and 48 haplotypes), d introgressed bp
by donor species, step 07 rule vs rule (c). Usage: plot.py RESULTS_DIR OUT_PREFIX   (writes OUT_PREFIX.png and .pdf)"""
import collections, csv, re, sys, time
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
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
# c: Y3, unique bp; solid: the 43 S. cerevisiae haplotypes (sub43, every set rerun on them), dashed: all 48 haplotypes
ax = axs[1, 0]
for f, ls, tag in (('y3-sub43.recall.unique.tsv', '-', '43 Sc'), ('y3.recall.unique.tsv', '--', '48')):
    rec = tsv(f'{R}/{f}')
    for s_, lab, c in (('tree_5_2_0.05', '5 nearest', '#1b9e77'), ('giant_0.99', '2 nearest', '#d95f02')):
        p = sorted((int(r['max_depth']), float(r['recall'])) for r in rec if r['set'] == s_)
        ax.plot([x for x, _ in p], [y for _, y in p], ls, marker='o', markersize=3, color=c, label=f'{lab}, {tag}')
        log(f'c {f} {s_}: ' + ', '.join(f'{x}:{y}' for x, y in p))
ax.set_xticks([1, 2, 3]); ax.set_xlabel('transitive depth (hops)'); ax.set_ylabel('bp recall vs all pairs'); ax.set_ylim(0, 1.05)
ax.legend(frameon=False, loc='center right', fontsize=7); ax.set_title('c  sparse alignment sets (wfmash)', loc='left', weight='bold')
# d: introgression, called bp by donor, step 07 rule (1 kb windows, margin, >= 10 kb) vs rule (c) (100 bp windows, nearest species)
ax = axs[1, 1]
def calls(f):
    d = collections.defaultdict(collections.Counter)
    for l in open(f):
        c, a, b, sp = l.rstrip('\n').split('\t'); d['#'.join(c.split('#')[:2])][sp] += int(b) - int(a)
    return d
k7, kc = calls(f'{R}/rulec/step07.kept.tsv'), calls(f'{R}/rulec/rulec.kept.tsv')
top = sorted(set(k7) | set(kc), key=lambda h: -(sum(k7[h].values()) + sum(kc[h].values())))[:7]
y, lab, mx = 0, [], 0
for h in top:
    for name, k, off in (('step 07', k7, 0), ('rule (c)', kc, 0.4)):
        left = 0
        for d in ('Sk', 'Sp', 'Seub'):
            ax.barh(y + off, k[h][d] / 1e3, left=left, height=0.38, color=COL[d], hatch='//' if name == 'rule (c)' else None, edgecolor='white', linewidth=0)
            left += k[h][d] / 1e3
        mx = max(mx, left)
    lab.append(h); y += 1
ax.set_yticks([i + 0.2 for i in range(len(top))]); ax.set_yticklabels(lab); ax.invert_yaxis(); ax.set_xlim(0, mx * 1.1)
ax.set_xlabel('called bp (kb); top bar step 07, hatched bar rule (c)')
ax.legend(handles=[Patch(color=COL[d], label=NAME[d]) for d in COL], frameon=False, loc='lower right', fontsize=7)
ax.set_title('d  introgressions, 7 haplotypes with most calls', loc='left', weight='bold')
log('d: ' + '; '.join(f'{h} step07 {dict(k7[h])} rulec {dict(kc[h])}' for h in top))
for e in ('png', 'pdf'): fig.savefig(f'{OUT}.{e}', dpi=200, bbox_inches='tight')
log(f'wrote {OUT}.png, {OUT}.pdf')
