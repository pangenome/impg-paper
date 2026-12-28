#!/usr/bin/env python3
"""Supplementary Figure S2 of the impg paper (figure/figS2-region-cost.pdf and .png) and its two tables (tables/correctness.tsv, tables/cost.tsv).
a, b: half "holdout", the 42 other S. cerevisiae haplotypes. a: tables/place.tsv (05-place.py), homologs of minimap2 asm20. b: tables/metrics.tsv (03-score.sh) and tables/copies.tsv (05-copies.sh).
c: tables of experiments/hprc-index/scripts/14-main.sh, the regions that got an answer (at least one interval).
Usage: 08-figure.py METRICS_TSV PLACE_TSV COPIES_TSV HUMAN_TABLES_DIR OUT_DIR"""
import csv, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# Fonts, sizes and colours of experiments/figures/plot_figures.py. FastGA and SYNG: its HUMAN_TOOLS before 7e6e51d (filled: alignments, hollow: SYNG index)
GREY, INK = '#666666', '#191919'
FS, FN, FL = 7.5, 7.3, 10.5
plt.rcParams.update({'font.size': FS, 'axes.titlesize': FS, 'axes.labelsize': FS, 'xtick.labelsize': FN, 'ytick.labelsize': FN,
                     'legend.fontsize': FN, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'font.family': 'DejaVu Sans', 'text.color': INK, 'axes.labelcolor': INK})
W, H = 7.0, 1.95
INPUTS = [('paf.d25k', 'FastGA alignments', dict(color='#0b3d82', marker='o')), ('syng.g30000.d25k', 'SYNG index', dict(color='#257de0', marker='o', markerfacecolor='white'))]
TABLE = INPUTS + [('syng.g50000.d25k', 'SYNG index, default gap 50000', None), ('paf.raw.d25k', 'FastGA alignments before the filter', None)]   # the last two only in tables/correctness.tsv
STRATA = [('all', 'all regions'), ('unique', 'unique sequence'), ('ty', 'Ty elements'), ('subtelomere', 'subtelomeres')]
DODGE = {'exact': 1, 'shred': 1.15, 'approx': 1 / 1.15}   # sideways shift, so that symbols and bars do not touch
PROGRAMS = [('exact', 'impg, exact', dict(color='#0b3d82', marker='o')), ('shred', 'Shredtools', dict(color='#8a8a8a', marker='s')), ('approx', 'impg, approximate', dict(color='#0b3d82', marker='^', linestyle=(0, (3, 1.5))))]
SIZES = [(10000, '10 kb'), (100000, '100 kb'), (1000000, '1 Mb'), (10000000, '10 Mb')]
metrics, place, copies, human, out = sys.argv[1:]
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
os.makedirs(f'{out}/tables', exist_ok=True); os.makedirs(f'{out}/figure', exist_ok=True)

m = {(r['setting'], r['stratum']): r for r in rd(metrics) if (r['half'], r['hapset'], r['class'], r['refine']) == ('holdout', 'cer42', 'all', 'off')}
pl = {(r['setting'], r['stratum']): r for r in rd(place) if (r['truth'], r['haplotypes'], r['half']) == ('minimap2 asm20', 'cer42', 'holdout')}
cp = {(r['setting'], r['stratum']): r for r in rd(copies)}
v = {}
with open(f'{out}/tables/correctness.tsv', 'w') as f:
    f.write('input\tstratum\tregions\thomologs\tfound\tfound_pct\tlisted_elsewhere\textra_calls\treturned_bases\tbases_outside\toutside_pct\toutside_in_copies\tin_copies_pct\n')
    for s, name, _ in TABLE:
        for t, _ in STRATA:
            r = {k: int(m[s, t][k]) for k in ('regions', 'truth_span', 'tp', 'fp', 'out_bp', 'overlap_bp')}; miss = r['out_bp'] - r['overlap_bp']
            found, other, n, c = (int(x) for x in (pl[s, t]['found'], pl[s, t]['elsewhere'], pl[s, t]['homologs'], cp[s, t]['outside_in_copies']))
            assert (n, found + other, miss) == (r['truth_span'], r['tp'], int(cp[s, t]['outside'])), (s, t)
            v[s, t] = 100 * found / n, 100 * miss / r['out_bp']
            f.write(f"{name}\t{t}\t{r['regions']}\t{n}\t{found}\t{v[s, t][0]:.2f}\t{other}\t{r['fp']}\t{r['out_bp']}\t{miss}\t{v[s, t][1]:.2f}\t{c}\t{100 * c / miss:.2f}\n")
c = {}
with open(f'{out}/tables/cost.tsv', 'w') as f:
    f.write('program\tregion_bp\tregions\tanswered\tmedian_s\tp10_s\tp90_s\tmedian_kib\n')
    for p, name, _ in PROGRAMS:
        for z, _ in SIZES:
            r = [x for x in rd(f'{human}/query.{p}.tsv') if int(x['size']) == z]; ok = [x for x in r if x['rows'] != '0']
            c[p, z] = np.percentile([float(x['wall_s']) for x in ok], [50, 10, 90])
            f.write(f"{name}\t{z}\t{len(r)}\t{len(ok)}\t" + '\t'.join(f'{x:.3f}' for x in c[p, z]) + f"\t{np.median([int(x['max_rss_kb']) for x in ok]):.0f}\n")

fig = plt.figure(figsize=(W, H))
box = lambda x, w, top: fig.add_axes([x / W, 0.34 / H, w / W, (H - 0.34 - top) / H])   # inches, all x axes at one height
def head(letter, x, title): fig.text(x / W, 1 - 0.01 / H, letter, fontsize=FL, fontweight='bold', va='top'); fig.text((x + 0.17) / W, 1 - 0.045 / H, title, va='top')
for i, (x, lim, step, lab) in enumerate(((0.95, (60, 100), 10, 'minimap2 homologs (%)'), (2.68, (0, 80), 20, 'returned bases (%)'))):
    ax = box(x, 1.44, 0.46)
    for k, (t, _) in enumerate(STRATA):
        ax.plot([v[s, t][i] for s, _, _ in INPUTS], [k, k], color='#c9c9c9', linewidth=1, zorder=1)
        for s, name, st in INPUTS: ax.plot(v[s, t][i], k, markersize=5, markeredgewidth=1, linewidth=0, zorder=3, clip_on=False, label=name if k == 0 else None, **st)
    ax.set_xlim(*lim); ax.set_xticks(range(lim[0], lim[1] + 1, step)); ax.set_ylim(len(STRATA) - 0.5, -0.5); ax.set_yticks(range(len(STRATA)))
    ax.set_yticklabels([l for _, l in STRATA] if i == 0 else []); ax.tick_params(axis='y', length=0); ax.grid(axis='x', color='#e4e4e4', linewidth=0.5); ax.set_axisbelow(True); ax.set_xlabel(lab, labelpad=1)
fig.legend(*ax.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(2.53 / W, 1 - 0.23 / H), ncol=2, frameon=False, handletextpad=0.1, columnspacing=1.5, borderaxespad=0, borderpad=0)
ax = box(4.86, 1.36, 0.25)
for p, name, st in PROGRAMS:
    x, y = [z * DODGE[p] for z, _ in SIZES], np.array([c[p, z] for z, _ in SIZES])
    ax.vlines(x, y[:, 1], y[:, 2], color=st['color'], linewidth=0.8, zorder=2); ax.plot(x, y[:, 0], markersize=4, linewidth=1.2, markeredgewidth=0, zorder=3, clip_on=False, **st)
    ax.annotate(name.replace(', ', ',\n'), (x[-1], y[-1, 0]), xytext=(6, 0), textcoords='offset points', va='center', fontsize=FN, annotation_clip=False)
ax.set_xscale('log'); ax.set_yscale('log'); ax.minorticks_off(); ax.set_xticks([z for z, _ in SIZES]); ax.set_xticklabels([l for _, l in SIZES]); ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(['0.1', '1', '10'])
ax.set_xlim(7000, 1.2e7); ax.set_ylim(0.04, 10); ax.grid(axis='y', color='#e4e4e4', linewidth=0.5); ax.set_axisbelow(True); ax.set_xlabel('region length', labelpad=1); ax.set_ylabel('wall time (s)', labelpad=1)
head('a', 0.02, 'homologs found'); head('b', 2.51, 'bases outside the best copy'); head('c', 4.42, 'one query on the human pangenome')
for e in ('pdf', 'png'): fig.savefig(f'{out}/figure/figS2-region-cost.{e}', dpi=300)
