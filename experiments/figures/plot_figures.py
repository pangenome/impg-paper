#!/usr/bin/env python3
"""Draw Fig. 2, 3, 4, 5 and Supp. Fig. S1 of the impg paper from the tables of one yeast235 subset.
Usage: plot_figures.py DATA_DIR OUT_DIR   (DATA_DIR = data/SUB, filled by run.sh)
Panels that the data cannot fill are drawn as an empty frame with a grey note that says why."""
import collections, glob, os, re, sys, textwrap, time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MaxNLocator

# Settings: change these, not the code below
REGIONS = ['CUP1', 'ENA']            # Fig. 2 rows (names of region/candidates.bed)
REGION_INPUT = 'fastga.none.paf'     # alignment set of Fig. 2
PARTITION_INPUT = 'fastga.none.paf'  # partition set of Fig. 3a
GRAPH_INPUT = 'wfmash.giant_0.99.paf'  # laced set of Fig. 3b and Supp. Fig. S1a (the only one laced on yeast12)
GRAPH_CHROM = 'chrV'                 # chromosome of Fig. 3a
FIG5_INPUT = 'fastga.none.paf'       # alignment set of Fig. 5a
GENOTYPE_SAMPLE = 'sra.AIS'          # public reads of Fig. 4b
REF = 'S288C#0'
COST_STEPS = [  # Supp. Fig. S1a: label, step (align:ALIGNER/SPARSIFY/FORMAT, syng, or a name of steps.tsv)
    ('align, FastGA, all pairs', 'align:fastga/none/paf'),
    ('align, wfmash, all pairs', 'align:wfmash/none/paf'),
    ('align, wfmash, giant:0.99', 'align:wfmash/giant_0.99/paf'),
    ('align, wfmash, tree:5:2:0.05', 'align:wfmash/tree_5_2_0.05/paf'),
    ('SYNG index', 'syng'),
    ('impg index, FastGA PAF', 'index.fastga.none.paf'),
    ('query, CUP1 -d 10k', 'region.fastga.none.paf.CUP1.query.d10k'),
    ('partition, BED', f'graph.{GRAPH_INPUT}.partition.bed'),
    ('partition, graphs', f'graph.{GRAPH_INPUT}.partition.gfa'),
    ('lace', f'graph.{GRAPH_INPUT}.lace'),
    ('depth', 'fig5.fastga.none.paf.depth'),
    ('untangle, PHR', 'fig5.fastga.none.paf.untangle.phr'),
    ('map + genotype-infer, 30X', 'genotype.sim.30.map.pack+genotype.sim.30.infer'),
]

# One palette for all figures (dataviz reference palette, validated with validate_palette.js, light mode)
SERIES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2']
SPECIES_COLOR = {'Saccharomyces cerevisiae': SERIES[0], 'Saccharomyces paradoxus': SERIES[1], 'Saccharomyces kudriavzevii': SERIES[2]}
SEQ = plt.get_cmap('Blues')
GREY, INK = '#666666', '#191919'
plt.rcParams.update({'font.size': 6.5, 'axes.titlesize': 6.5, 'axes.labelsize': 6.5, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
                     'legend.fontsize': 6, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'font.family': 'DejaVu Sans', 'text.color': INK, 'axes.labelcolor': INK})
W = 7.0  # two-column width, inches

D, OUT = sys.argv[1:3]
SUB = os.path.basename(os.path.normpath(D))
def log(m): print(f"[{time.strftime('%F %T %Z')}] plot_figures: {m}", file=sys.stderr, flush=True)
def tsv(path, header=True):
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(D, path)) if l.strip() and not l.startswith('#')]
    return [dict(zip(rows[0], r)) for r in rows[1:]] if header else rows
hap = lambda s: '#'.join(s.split('#')[:2])
short = lambda sp: 'S. ' + sp.split()[1]

SPECIES = dict(tsv(f'input/{SUB}.species.tsv', header=False))
HAPS = [REF] + [h for h in SPECIES if h != REF]
NHAP, NSAMPLE = len(HAPS), len({h.split('#')[0] for h in HAPS})
NCER = sum(sp == 'Saccharomyces cerevisiae' for sp in SPECIES.values())
log(f'data {D}, output {OUT}, subset {SUB}: {NHAP} haplotypes of {NSAMPLE} samples, {NCER} S. cerevisiae; regions {REGIONS}')

def letter(ax, s, x=-0.02, y=1.03):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, weight='bold', ha='right', va='bottom')
def placeholder(ax, title, note):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_linestyle((0, (3, 2))); s.set_edgecolor('#aaaaaa')
    ax.set_title(title, loc='left')
    wide = ax.get_position().width * ax.figure.get_figwidth() * 72 / 3.8  # characters per line at 6 pt
    ax.text(0.5, 0.5, textwrap.fill(note, int(wide), break_long_words=False, break_on_hyphens=False), transform=ax.transAxes, ha='center', va='center', color=GREY, fontsize=6, style='italic')
    log(f'placeholder "{title}": {note}')
def save(fig, name):
    path = os.path.join(OUT, f'{name}.pdf')
    fig.savefig(path); plt.close(fig); log(f'wrote {path}')
def kib_gb(x): return float(x) * 1024 / 1e9
def wall_s(x):  # GNU time wall clock: [h:]m:ss.ss
    p = [float(v) for v in x.split(':')]
    return sum(v * 60 ** i for i, v in enumerate(reversed(p)))

STEPS = {}
for r in tsv('steps.tsv', header=False):
    if r[0] in STEPS: log(f'steps.tsv: {r[0]} appears again (rerun), the last row is kept')
    STEPS[r[0]] = {'exit': int(r[1]), 'wall': float(r[2]), 'rss_gb': kib_gb(r[5])}
log(f'steps.tsv: {len(STEPS)} steps')

# Fig. 2: one row per region
cands = {r[3]: r for r in tsv('region/candidates.bed', header=False)}
hrows = [r for r in tsv('region/haplotypes.tsv') if r['input'] == REGION_INPUT]
regrows = {r['candidate']: r for r in tsv('region/regions.tsv') if r['input'] == REGION_INPUT}
def ncopies(field):  # "G:N90/N80(range),G2:..." -> sum of N80
    return sum(int(m) for m in re.findall(r':\d+/(\d+)', field))
H = 1.25 + 2.0 * len(REGIONS)
fig = plt.figure(figsize=(W, H))
gs = fig.add_gridspec(len(REGIONS), 6, width_ratios=[1.0, 0.32, 1.35, 0.8, 0.85, 0.9], left=0.088, right=0.9,
                      top=1 - 0.85 / H, bottom=0.75 / H, wspace=0.85, hspace=0.75)
HEAD = [(0, 'a', 'impg query: copies, identity'), (2, 'b', 'graph (query -o gfa)'), (3, 'c', 'impg similarity'), (5, 'd', 'impg refine')]
for i, name in enumerate(REGIONS):
    ctg, a, b = cands[name][0], int(cands[name][1]), int(cands[name][2])
    rows = {r['haplotype']: r for r in hrows if r['candidate'] == name}
    g = regrows[name]
    y = {h: k for k, h in enumerate(HAPS)}
    log(f'Fig. 2 {name} {ctg}:{a}-{b}: ' + '; '.join(f"{h} copies {ncopies(rows[h]['copies_in_impg_interval(N90/N80,identity_range)'])} "
        f"genome-wide {ncopies(rows[h]['copies_genome_wide(N90/N80,identity_range)'])} bp {rows[h]['d10k_bp']} id {rows[h]['d0_paf_identity']} "
        f"spans {rows[h]['refine_spans_both_ends']}" for h in HAPS))
    # a: copies and identity
    ax = fig.add_subplot(gs[i, 0])
    cin = [ncopies(rows[h]['copies_in_impg_interval(N90/N80,identity_range)']) for h in HAPS]
    call = [ncopies(rows[h]['copies_genome_wide(N90/N80,identity_range)']) for h in HAPS]
    ax.barh(range(NHAP), cin, color=[SPECIES_COLOR[SPECIES[h]] for h in HAPS], height=0.7)
    ax.scatter(call, range(NHAP), s=9, facecolor='none', edgecolor=INK, linewidth=0.5, zorder=3, clip_on=False)
    xmax = max(call + cin) + 0.5
    for k, h in enumerate(HAPS):
        idn = rows[h]['d0_paf_identity']
        lab = 'query' if h == REF else ('none' if rows[h]['d10k_intervals'] == '0' else f'{100 * float(idn):.1f}%')
        ax.text(1.04, k, lab, va='center', fontsize=6, color=GREY, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.text(1.04, -1.1, 'identity', va='bottom', fontsize=6, color=GREY, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.set_ylim(NHAP - 0.5, -0.5); ax.set_xlim(0, xmax)
    ax.set_xlabel(f'{name} copies')
    ax.set_title(f'{name}: {REF.split("#")[0]} {ctg.split("#")[-1]}:{a / 1e3:,.0f}-{b / 1e3:,.0f} kb', loc='left', x=-0.5, y=1.1, fontsize=7.5, weight='bold')
    # b: graph of the region, path depth along the node order
    ax = fig.add_subplot(gs[i, 2])
    bins = tsv(f'region/{REGION_INPUT}/{name}.gfa.bins.tsv')
    nb = max(int(r['bin']) for r in bins) + 1
    gbp = max(int(r['end_bp']) for r in bins)
    mat = [[0.0] * nb for _ in HAPS]
    for r in bins:
        k = y[hap(r['path'])]; mat[k][int(r['bin'])] = max(mat[k][int(r['bin'])], float(r['depth']))
    vmax = max(max(m) for m in mat)
    top = max(2, int(round(vmax)))
    cmap = ListedColormap(['#ffffff'] + [SEQ(0.3 + 0.7 * j / (top - 1)) for j in range(top)])
    norm = BoundaryNorm([0, 0.05] + [j + 0.5 for j in range(1, top)] + [max(vmax, top) + 0.5], cmap.N)
    im = ax.imshow(mat, aspect='auto', cmap=cmap, norm=norm, extent=(0, gbp / 1e3, NHAP - 0.5, -0.5), interpolation='nearest')
    ax.set_yticks(range(NHAP)); ax.set_yticklabels([]); ax.set_xlabel('graph position (kb, node order)')
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, ticks=[1, top])
    cb.set_label('visits per path', fontsize=6, labelpad=1); cb.outline.set_linewidth(0.4)
    ax.set_title(f"{int(g['gfa_S']):,} nodes, {int(g['gfa_bp']):,} bp, {g['gfa_P']} paths", loc='left', fontsize=6, color=GREY)
    log(f"Fig. 2b {name}: graph {g['gfa_S']} segments {g['gfa_bp']} bp {g['gfa_P']} paths, max path depth in a bin {vmax:.2f}")
    # c: pairwise identity and PCA (impg similarity)
    sim = {(r['group.a'], r['group.b']): float(r['estimated.identity']) for r in tsv(f'region/{REGION_INPUT}/{name}.similarity.tsv')}
    present = [h for h in HAPS if (h, h) in sim]
    ax = fig.add_subplot(gs[i, 3])
    m = [[sim.get((p, q), float('nan')) for q in present] for p in present]
    lo = min(v for row in m for v in row)
    im = ax.imshow(m, cmap='Blues', vmin=lo, vmax=1, interpolation='nearest')
    ax.set_xticks([]); ax.set_yticks([])
    for k, h in enumerate(present):
        ax.add_patch(Rectangle((-1.6, k - 0.5), 0.9, 1, color=SPECIES_COLOR[SPECIES[h]], clip_on=False))
        ax.add_patch(Rectangle((k - 0.5, len(present) - 0.5 + 0.7), 1, 0.9, color=SPECIES_COLOR[SPECIES[h]], clip_on=False))
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.07, pad=0.12, ticks=[lo, 1], format='%.2f')
    cb.set_label('pairwise identity', fontsize=6, labelpad=1); cb.outline.set_linewidth(0.4)
    ax.set_title(f'{len(present)} haplotypes', loc='left', fontsize=6, color=GREY)
    log(f'Fig. 2c {name}: {len(present)} haplotypes in the similarity table, identity {lo:.4f} to 1')
    ax = fig.add_subplot(gs[i, 4])
    pcs = collections.defaultdict(dict)
    for r in tsv(f'region/{REGION_INPUT}/{name}.pca.tsv'): pcs[r['group']][int(r['PC.rank'])] = float(r['PC.value'])
    for h, v in pcs.items():
        ax.scatter(v[1], v[2], s=14, color=SPECIES_COLOR[SPECIES[h]], edgecolor='white', linewidth=0.4, zorder=3)
    ax.annotate(REF.split('#')[0], (pcs[REF][1], pcs[REF][2]), xytext=(-3, 0), textcoords='offset points', fontsize=6, ha='right', va='center')
    ax.set_xlabel('PC1'); ax.set_ylabel('PC2', labelpad=0); ax.margins(0.15)
    ax.xaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_locator(MaxNLocator(4))
    log(f'Fig. 2c {name} PCA: ' + '; '.join(f'{h} {v[1]:.3f},{v[2]:.3f}' for h, v in pcs.items()))
    # d: refine, homologs that span both ends
    ax = fig.add_subplot(gs[i, 5])
    for k, h in enumerate(HAPS):
        c = SPECIES_COLOR[SPECIES[h]]; span = rows[h]['refine_spans_both_ends'] == 'yes'
        ax.barh(k, int(rows[h]['d10k_bp']) / 1e3, height=0.7, color=c if span else 'white', edgecolor=c, linewidth=0.7)
    ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.yaxis.tick_right(); ax.set_ylim(NHAP - 0.5, -0.5)
    ax.set_xlabel('homolog length (kb)')
    ax.set_title(f"span both ends: {g['refine_support_before']} before,\n{g['refine_support_after']} after; "
                 f"extension {g['refine_left_ext_bp']} + {g['refine_right_ext_bp']} bp", loc='left', fontsize=6, color=GREY)
    log(f"Fig. 2d {name}: support before {g['refine_support_before']} after {g['refine_support_after']}, extension {g['refine_left_ext_bp']} {g['refine_right_ext_bp']}")
for col, l, t in HEAD:
    x0 = gs[0, col].get_position(fig).x0
    fig.text(x0 - 0.012, 1 - 0.42 / H, l, fontsize=9, weight='bold', ha='right', va='bottom')
    fig.text(x0, 1 - 0.42 / H, t, fontsize=6.5, ha='left', va='bottom')
fig.legend(handles=[Patch(color=c, label=short(s)) for s, c in SPECIES_COLOR.items() if s in SPECIES.values()] +
           [Patch(color=GREY, label='a: copies inside the impg region'),
            Line2D([], [], marker='o', linestyle='', markerfacecolor='none', markeredgecolor=INK, markersize=3.5, label='a: copies anywhere (identity >= 0.80)'),
            Patch(facecolor='white', edgecolor=GREY, label='d: hollow, does not span both ends')],
           loc='lower center', bbox_to_anchor=(0.5, 0), ncol=3, frameon=False, handlelength=1, columnspacing=1.5)
fig.suptitle(f"Fig. 2  {' and '.join(REGIONS)} across {NHAP} haplotypes ({SUB}, {REGION_INPUT})", x=0.01, y=1 - 0.04 / H, ha='left', va='top', fontsize=7.5, weight='bold')
save(fig, 'fig2-region')

# Fig. 3: a partitions along one chromosome of every haplotype, b-c placeholders
fai = [r for r in tsv(f'input/{SUB}.fa.fai', header=False)]
clen = {r[0]: int(r[1]) for r in fai}
pst = {os.path.basename(os.path.dirname(p)): tsv(os.path.relpath(p, D))[0] for p in sorted(glob.glob(f'{D}/graph/*/partition.stats.tsv'))}
for k, v in pst.items(): log(f"partition {k}: {v['partitions']} partitions, {int(v['uncovered_bp']):,} bp uncovered, {int(v['bp_in_2plus_partitions']):,} bp in 2+ partitions")
parts = tsv(f'graph/{PARTITION_INPUT}/partitions.bed', header=False)
pat = re.compile(rf'#{GRAPH_CHROM}(_\d+)?$')
ctgs = [c for h in HAPS for c in clen if hap(c) == h and pat.search(c)]
refparts = [p[3] for p in sorted((p for p in parts if p[0] == f'{REF}#{GRAPH_CHROM}'), key=lambda p: int(p[1]))]
order = list(dict.fromkeys(refparts))
fig = plt.figure(figsize=(W, 3.1))
gs = fig.add_gridspec(1, 3, width_ratios=[2.3, 1, 1], left=0.12, right=0.99, top=0.82, bottom=0.18, wspace=0.25)
ax = fig.add_subplot(gs[0, 0])
for k, c in enumerate(ctgs):
    ax.add_patch(Rectangle((0, k - 0.3), clen[c] / 1e6, 0.6, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
    for p in parts:
        if p[0] != c: continue
        s, e = int(p[1]) / 1e6, int(p[2]) / 1e6
        if p[3] in order:
            j = order.index(p[3])
            ax.add_patch(Rectangle((s, k - 0.3), e - s, 0.6, color=SEQ(0.75) if j % 2 == 0 else SEQ(0.4), linewidth=0))
            if e - s > 0.035: ax.text((s + e) / 2, k, p[3], ha='center', va='center', fontsize=6, color='white' if j % 2 == 0 else INK)
        else:
            ax.add_patch(Rectangle((s, k - 0.3), e - s, 0.6, color='#d9d9d9', linewidth=0))
ax.set_yticks(range(len(ctgs))); ax.set_yticklabels(ctgs); ax.set_ylim(len(ctgs) - 0.5, -0.5)
ax.set_xlim(0, max(clen[c] for c in ctgs) / 1e6 * 1.01); ax.set_xlabel(f'position on the contig (Mb)')
s = pst[PARTITION_INPUT]
ax.set_title(f"impg partition -w 100k on {PARTITION_INPUT}: {s['partitions']} partitions,\n{int(s['uncovered_bp']):,} bp in none, "
             f"{int(s['bp_in_2plus_partitions']):,} bp in two", loc='left')
ax.legend(handles=[Patch(color=SEQ(0.75), label=f'partition on {REF} {GRAPH_CHROM} (id, alternating shade)'),
                   Patch(color='#d9d9d9', label='other partitions')], loc='upper left', bbox_to_anchor=(0, -0.14), ncol=2, frameon=False, fontsize=6)
letter(ax, 'a', x=-0.2)
log(f'Fig. 3a: {len(ctgs)} {GRAPH_CHROM} contigs, partitions on {REF} {GRAPH_CHROM} in order {order}')
regs = tsv('region/regions.tsv')
nfail = sum(r['vcf_snv'] == 'NA' for r in regs)
lc = tsv(f'graph/{GRAPH_INPUT}/laced.check.tsv')[0]
ax = fig.add_subplot(gs[0, 1]); letter(ax, 'b', x=-0.03)
placeholder(ax, 'laced graph vs PGGB', f"Not computed: impg gfa2vcf exits 1 on the chrV graph (\"mixed variant types at one site\"). "
            f"Laced graph ({GRAPH_INPUT}): {lc['paths_equal']} of {lc['paths']} paths spell their sequence.")
ax = fig.add_subplot(gs[0, 2]); letter(ax, 'c', x=-0.03)
placeholder(ax, 'variants of one region', f"Not computed: impg gfa2vcf exits 1 (\"mixed variant types at one site\") on "
            f"{nfail} of {len(regs)} region graphs, {' and '.join(n for n in REGIONS if regrows[n]['vcf_snv'] == 'NA')} included.")
fig.suptitle(f'Fig. 3  From one FASTA file to a pangenome graph ({NHAP} haplotypes, {SUB})', x=0.01, ha='left', fontsize=7.5, weight='bold')
save(fig, 'fig3-graph')

# Fig. 4: a simulated reads, b public reads along the chromosomes, c placeholder
summ = {r['sample']: r for r in tsv('genotype/score/summary.tsv')}
refbp = sum(int(r[2]) - int(r[1]) for r in tsv('region/tiles.bed', header=False))
def depth_x(sample):
    rs = tsv(f'genotype/{sample}.readstats.tsv', header=False)[0]
    return int(rs[1]) / refbp
fig = plt.figure(figsize=(W, 3.0))
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 2.4, 0.95], left=0.07, right=0.99, top=0.8, bottom=0.25, wspace=0.3)
ax = fig.add_subplot(gs[0, 0])
samples = sorted((s for s in summ if s.startswith('sim.')), key=lambda s: int(s.split('.')[1])) + [GENOTYPE_SAMPLE]
cols = [('both_correct', SEQ(0.85), 'both correct'), ('one_correct', SEQ(0.45), 'one correct'), ('none_correct', '#d9d9d9', 'none correct')]
for k, sname in enumerate(samples):
    r, base = summ[sname], 0
    for key, c, _ in cols:
        v = int(r[key]) / int(r['windows_scored']); ax.bar(k, v, bottom=base, color=c, width=0.7, edgecolor='white', linewidth=0.5); base += v
    ax.text(k, 1.02, f"{float(r['both_correct_bp_fraction']):.2f}", ha='center', fontsize=6)
    log(f"Fig. 4a {sname}: {depth_x(sname):.1f}X, windows scored {r['windows_scored']}, both {r['both_correct']}, one {r['one_correct']}, none {r['none_correct']}, both-correct bp fraction {r['both_correct_bp_fraction']}")
ax.set_xticks(range(len(samples)))
ax.set_xticklabels([f"{depth_x(s):.0f}X" for s in samples[:-1]] + [f"{GENOTYPE_SAMPLE.split('.')[1]}\n{depth_x(GENOTYPE_SAMPLE):.0f}X"])
ax.axvline(len(samples) - 1.5, color='#bbbbbb', linewidth=0.5)
ax.set_ylim(0, 1.1); ax.set_ylabel('fraction of windows'); ax.set_xlabel('read depth')
truth = summ[samples[0]]['true_haplotypes'].split(',')[0].split('#')[0]
ax.set_title(f'simulated ({truth} left out) | public;\nnumber: both-correct bp fraction', loc='left')
ax.legend(handles=[Patch(color=c, label=l) for _, c, l in cols], loc='upper left', bbox_to_anchor=(-0.25, -0.25), ncol=2, frameon=False, handlelength=0.8, columnspacing=0.6)
letter(ax, 'a', x=-0.25)
ax = fig.add_subplot(gs[0, 1])
mos = tsv(f'genotype/{GENOTYPE_SAMPLE}.mosaic.tsv', header=False)  # the column header starts with '#'
refctg = [c for c in clen if hap(c) == REF and not c.endswith('chrMT')]
y = {c: k for k, c in enumerate(refctg)}
panel = [h for h in HAPS if SPECIES[h] == 'Saccharomyces cerevisiae']
hcol = {h: SERIES[k] for k, h in enumerate(panel)}
drawn, skipped, bp = set(), set(), collections.Counter()
for r in mos:
    ph, win, c, s, e, path = r[0], r[1], r[2], int(r[3]), int(r[4]), r[5]
    if c not in y: skipped.add(win); continue
    drawn.add(win); bp[hap(path)] += e - s
    ax.add_patch(Rectangle((s / 1e6, y[c] - 0.38 + 0.4 * int(ph)), (e - s) / 1e6, 0.36, color=hcol[hap(path)], linewidth=0))
for c in refctg: ax.add_patch(Rectangle((0, y[c] - 0.38), clen[c] / 1e6, 0.76, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
ax.set_yticks(range(len(refctg))); ax.set_yticklabels([c.split('#')[-1] for c in refctg]); ax.set_ylim(len(refctg) - 0.5, -0.5)
ax.set_xlim(0, max(clen[c] for c in refctg) / 1e6 * 1.01); ax.set_xlabel(f'position on {REF} (Mb)')
true = summ[GENOTYPE_SAMPLE]['true_haplotypes']
ax.set_title(f"{GENOTYPE_SAMPLE.split('.')[1]} reads, {len(panel)}-haplotype SYNG panel, two called haplotypes per window (true: {true});\n"
             f"both correct on {float(summ[GENOTYPE_SAMPLE]['both_correct_bp_fraction']):.2f} of the bp", loc='left')
ax.legend(handles=[Patch(color=hcol[h], label=h) for h in panel], loc='upper left', bbox_to_anchor=(0, -0.15), frameon=False, ncol=len(panel), fontsize=6, handlelength=0.8, columnspacing=1)
letter(ax, 'b', x=-0.05)
log(f'Fig. 4b {GENOTYPE_SAMPLE}: {len(drawn)} windows drawn on {REF}, {len(skipped)} windows on other contigs not drawn; bp per called haplotype (two phases) {dict(bp)}')
ax.text(1.0, 1.0, f'{len(skipped)} windows outside {REF} contigs not drawn', transform=ax.transAxes, fontsize=6, color=GREY, ha='right', va='top')
ax = fig.add_subplot(gs[0, 2]); letter(ax, 'c', x=-0.03)
placeholder(ax, 'human: COSIGT', 'Not in this run: human data (COSIGT, 93.9% CMRG and 96.7% SV regions at 30X) come from a separate experiment.')
fig.suptitle(f'Fig. 4  Genotyping with a SYNG panel of {NCER} S. cerevisiae haplotypes ({SUB})', x=0.01, ha='left', fontsize=7.5, weight='bold')
save(fig, 'fig4-genotype')

# Fig. 5: a samples with a homolog along the reference, its distribution; b-c placeholders
F5 = f'fig5/{FIG5_INPUT}'
dep = []
for p in glob.glob(f'{D}/{F5}/depth.depth*.bed'):
    n = int(re.search(r'depth(\d+)\.bed$', p).group(1))
    dep += [(r[0], int(r[1]), int(r[2]), n) for r in tsv(os.path.relpath(p, D), header=False)]
dist, sec = {}, None
for l in open(f'{D}/{F5}/depth.summary.txt'):
    if l.startswith('Pangenome-wide'): sec = 'pan'
    m = re.match(r'\s*depth=(\d+): (\d+) bp', l)
    if sec == 'pan' and m: dist[int(m.group(1))] = int(m.group(2))
refctg_all = [c for c in clen if hap(c) == REF]
fig = plt.figure(figsize=(W, 2.9))
gs = fig.add_gridspec(1, 4, width_ratios=[2.2, 0.75, 0.9, 0.9], left=0.075, right=0.985, top=0.8, bottom=0.15, wspace=0.35)
ax = fig.add_subplot(gs[0, 0])
cmap = ListedColormap([SEQ(0.15 + 0.85 * j / (NSAMPLE - 1)) for j in range(NSAMPLE)])
norm = BoundaryNorm([j + 0.5 for j in range(NSAMPLE + 1)], cmap.N)
yy = {c: k for k, c in enumerate(refctg_all)}
refbp_dep = collections.Counter()
for c, s, e, n in dep:
    if c in yy:
        ax.add_patch(Rectangle((s / 1e6, yy[c] - 0.38), (e - s) / 1e6, 0.76, color=cmap(norm(n)), linewidth=0)); refbp_dep[n] += e - s
for c in refctg_all: ax.add_patch(Rectangle((0, yy[c] - 0.38), clen[c] / 1e6, 0.76, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
ax.set_yticks(range(len(refctg_all))); ax.set_yticklabels([c.split('#')[-1] for c in refctg_all]); ax.set_ylim(len(refctg_all) - 0.5, -0.5)
ax.set_xlim(0, max(clen[c] for c in refctg_all) / 1e6 * 1.01); ax.set_xlabel(f'position on {REF} (Mb)')
ax.set_title(f'impg depth ({FIG5_INPUT}) along {REF}, {sum(refbp_dep.values()) / 1e6:.1f} Mb;\ncolor: samples with a homolog, as in the bars', loc='left')
letter(ax, 'a', x=-0.06)
log(f'Fig. 5a: {len(dep)} depth intervals, {REF} bp per depth {dict(sorted(refbp_dep.items()))}; all sequences bp per depth {dist}')
ax = fig.add_subplot(gs[0, 1])
tot = sum(dist.values())
ax.barh(list(dist), [v / 1e6 for v in dist.values()], color=[cmap(norm(n)) for n in dist], height=0.75)
for n, v in dist.items(): ax.text(v / 1e6 + 1, n, f'{100 * v / tot:.0f}%', va='center', fontsize=6, color=GREY)
ax.set_yticks(list(dist)); ax.invert_yaxis(); ax.set_xlabel('Mb, every base once'); ax.set_ylabel(f'samples with a homolog (of {NSAMPLE})', labelpad=1)
ax.set_xlim(0, max(dist.values()) / 1e6 * 1.35)
ax.set_title(f'all {NHAP} haplotypes,\n{tot / 1e6:.1f} Mb', loc='left')
phr = [r for r in tsv(f'{F5}/phr.tsv') if r['region_start'] != '.']
ax = fig.add_subplot(gs[0, 2]); letter(ax, 'b', x=-0.03)
placeholder(ax, 'PHRs at chromosome ends', f"Too few to plot: {len(phr)} of {len(tsv(f'{F5}/phr.tsv'))} sequence ends carry a PHR in {NHAP} haplotypes "
            f"({', '.join(r['seq'] + ' ' + r['arm'] for r in phr) or 'none'}).")
ax = fig.add_subplot(gs[0, 3]); letter(ax, 'c', x=-0.03)
placeholder(ax, 'one chromosome end', f'No chromosome end with PHRs in more than one haplotype ({NHAP} haplotypes).')
fig.suptitle(f'Fig. 5  Conservation and pseudo-homolog regions (PHRs) in {NHAP} haplotypes ({SUB})', x=0.01, ha='left', fontsize=7.5, weight='bold')
save(fig, 'fig5-yeast')

# Supp. Fig. S1: a cost per step, b impg graph vs PGGB on chrV, c recall, d placeholder
def cost(step):
    if step.startswith('align:'):
        r = tsv(f"align/{step[6:]}/prof/align.summary.tsv")[0]
    elif step == 'syng':
        r = tsv('syng/syng.summary.tsv')[0]
    else:
        parts_ = [STEPS[s] for s in step.split('+')]
        bad = [s for s, p in zip(step.split('+'), parts_) if p['exit'] != 0]
        if bad: sys.exit(f'cost step {step}: {bad} exited non-zero')
        return sum(p['wall'] for p in parts_), max(p['rss_gb'] for p in parts_)
    if r['exit'] != '0': sys.exit(f'cost step {step}: exit {r["exit"]}')
    return wall_s(r['wall']), kib_gb(r['peak_tree_rss_kib'])
costs = [(l, *cost(s)) for l, s in COST_STEPS]
for l, w, m in costs: log(f'S1a {l}: {w:.2f} s, {m:.3f} GB')
fig = plt.figure(figsize=(W, 5.0))
gsa = fig.add_gridspec(1, 2, left=0.2, right=0.97, top=0.9, bottom=0.55, wspace=0.12)
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.15, 0.8], left=0.14, right=0.985, top=0.39, bottom=0.17, wspace=0.55)
ax1, ax2 = fig.add_subplot(gsa[0, 0]), fig.add_subplot(gsa[0, 1])
for ax, k, lab in ((ax1, 1, 'wall time (s)'), (ax2, 2, 'peak memory (GB)')):
    ax.barh(range(len(costs)), [c[k] for c in costs], color=SERIES[0], height=0.65)
    ax.set_xscale('log'); ax.invert_yaxis(); ax.set_xlabel(lab)
    for j, c in enumerate(costs):
        ax.text(c[k] * 1.3, j, f'{c[k]:.3g}', va='center', fontsize=6, color=GREY)
    ax.set_xlim(min(c[k] for c in costs) / 2, max(c[k] for c in costs) * 30)
ax1.set_yticks(range(len(costs))); ax1.set_yticklabels([c[0] for c in costs]); ax2.set_yticks([])
ax1.set_title(f'cost of each step ({SUB})', loc='left')
letter(ax1, 'a', x=-0.5)
ax = fig.add_subplot(gs[0, 0])
gc = {('impg' if 'impg.gfa' in r['graph'] else 'pggb'): r for r in tsv('graph/chrV/gfa.check.tsv') if r['graph'] != 'graph'}
meas = [('wall time (s)', STEPS['graph.chrV.impg.graph']['wall'], STEPS['graph.chrV.pggb']['wall'], '{:.0f}'),
        ('peak memory (GB)', STEPS['graph.chrV.impg.graph']['rss_gb'], STEPS['graph.chrV.pggb']['rss_gb'], '{:.2f}'),
        ('graph bp (Mb)', int(gc['impg']['segment_bp']) / 1e6, int(gc['pggb']['segment_bp']) / 1e6, '{:.2f}'),
        ('nodes (k)', int(gc['impg']['segments']) / 1e3, int(gc['pggb']['segments']) / 1e3, '{:.0f}')]
for j, (l, a_, b_, f) in enumerate(meas):
    ax.barh(j, a_ / b_, color=SERIES[0], height=0.6)
    ax.text(max(a_ / b_, 1) + 0.04, j, f'{f.format(a_)} / {f.format(b_)}', va='center', fontsize=6, color=GREY)
    log(f'S1b {l}: impg {a_} PGGB {b_}')
ax.axvline(1, color=GREY, linewidth=0.5, linestyle=(0, (2, 2)))
ax.set_yticks(range(len(meas))); ax.set_yticklabels([m[0] for m in meas]); ax.invert_yaxis(); ax.set_xlim(0, 2.1)
ax.set_xlabel('impg graph / PGGB')
nctg = gc['impg']['fasta_sequences']
ax.set_title(f'chrV, {nctg} contigs: impg vs PGGB', loc='left')
letter(ax, 'b', x=-0.5)
ax = fig.add_subplot(gs[0, 1])
rec = tsv('region/recall.tsv')
lines = [('wfmash.giant_0.99.paf', 'giant:0.99 / all pairs (wfmash)'), ('wfmash.tree_5_2_0.05.paf', 'tree:5:2:0.05 / all pairs (wfmash)'),
         ('wfmash.none.paf', 'wfmash / FastGA, all pairs'), ('syng', f'SYNG / FastGA ({NCER} S. cerevisiae)')]
for k, (lab_, txt) in enumerate(lines):
    pts = sorted((int(r['max_depth']), float(r['recall'])) for r in rec if r['input'] == lab_)
    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=SERIES[k], marker='o', markersize=3, linewidth=1.2, label=txt)
    log(f'S1c {lab_}: recall by -m ' + ', '.join(f'{m}:{v}' for m, v in pts))
ax.set_xticks([1, 2, 3]); ax.set_xlabel('transitive depth (-m)'); ax.set_ylabel('bp recall'); ax.set_ylim(0, 1.05)
ax.legend(loc='upper left', bbox_to_anchor=(-0.25, -0.28), ncol=2, frameon=False, fontsize=6, handlelength=1.2, columnspacing=1)
ax.set_title('recall of 100 kb tiles', loc='left')
letter(ax, 'c', x=-0.2)
ax = fig.add_subplot(gs[0, 2]); letter(ax, 'd', x=-0.03)
placeholder(ax, 'query time vs region size', 'Not in this run: the HPRC comparison (impg vs Shredtools vs vg chunk) is a separate human experiment.')
fig.suptitle(f'Supplementary Fig. S1  Cost and speed ({NHAP} haplotypes, {SUB})', x=0.01, ha='left', fontsize=7.5, weight='bold')
save(fig, 'figS1-cost')
log('done')
