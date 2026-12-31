#!/usr/bin/env python3
"""Draw Fig. 2, 3, 4, 5 and Supp. Fig. S1 of the impg paper from the tables of one yeast235 subset (Fig. 5: always the 48 haplotypes of sub48).
Usage: plot_figures.py DATA_DIR OUT_DIR   (DATA_DIR = data/SUB, filled by run.sh)
Panels that the data cannot fill are drawn as an empty frame with a grey note that says why."""
import collections, os, re, sys, textwrap, time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import Bbox
from matplotlib.ticker import FuncFormatter, MaxNLocator, NullFormatter
from pypdf import PdfReader, PdfWriter, Transformation

# Settings: change these, not the code below
REGIONS = ['CUP1', 'ENA']            # Fig. 2 rows (names of region/candidates.bed)
REGION_INPUT = 'fastga.none.paf'     # alignment set of Fig. 2
REFINE = 'ACT1'                      # region of Fig. 2e
PARTITION_INPUTS = [('wfmash.none.paf', 'wfmash, all pairs'), ('wfmash.tree_5_2_0.05.paf', 'wfmash, sparse, 5 nearest'),  # Fig. 3b columns; the first is
                    ('wfmash.giant_0.99.paf', 'wfmash, sparse, 2 nearest')]  # the reference of the bp-pair agreement (user, 2026-12-18)
TRANSLOC = ('CIH#1#chrVIII_chrXII', 'chrVIII', 'chrXII', (253383, 259293))  # Fig. 3b right: translocated contig, its two chromosomes, Ty at the junction
CHR_COLOR = {'chrVIII': '#c8491a', 'chrXII': '#00b894'}  # chromosome colours of the Fig. 3a schema (chr 1, chr 2)
GRAPH_INPUT = 'wfmash.giant_0.99.paf'  # laced set of Fig. 3c-d and Supp. Fig. S1a (the only one laced on yeast12)
GRAPH_CHROM = 'chrV'                 # chromosome of Fig. 3b
SCHEMA_PDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig3-schema', 'partition_lace_gfa2vcf.pdf')  # Fig. 3a, from mock.py
QUERY_PDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fig2-schema', 'query.pdf')  # Fig. 2a, from mock.py
FIG5_INPUT = 'fastga.none.paf'       # alignment set of Fig. 5
FIG5_RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'sub48', 'results')  # the 48 haplotypes of Fig. 5, tables of experiments/sub48
FIG5_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'data', 'sub48')  # the tables of Fig. 5 made by run-sub48.sh
GENOTYPE_SAMPLE = 'sra.CIH'          # public reads of Fig. 4b (experiments/fig4-independent-reads)
HUMAN_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'genotype-human', 'tables', 'tests.accuracy.tsv')  # Fig. 4c and d
HUMAN_PAIRS = HUMAN_TSV.replace('accuracy', 'read-pairs')  # impg on read pairs, FastGA and wfmash graphs
HUMAN_TOOLS = [('cosigt', 'COSIGT'), ('locityper-1.8.2', 'Locityper'), ('impg.fastga', 'impg, FastGA'), ('impg.wfmash', 'impg, wfmash'), ('impg.syng', 'impg, SYNG')]
# Classes and colours of the COSIGT paper (its Fig. 2b and 2c), with its two lowest QV ratios in one class (at most 1% of the sample-regions)
QV = [('high_qv', '#44AA99', 'above 33'), ('qv_23_33', '#117733', '23 to 33'), ('qv_17_23', '#999933', '17 to 23'), ('qv_to_17', '#DDCC77', 'up to 17')]
QVR = [('qvfrac_over_0.8', '#382A54', '0.8 to 1'), ('qvfrac_0.6_0.8', '#3B5698', '0.6 to 0.8'), ('qvfrac_0.4_0.6', '#3488A6', '0.4 to 0.6'), ('qvfrac_to_0.2 qvfrac_0.2_0.4', '#B9C4E3', 'up to 0.4')]
HUMAN = [  # one entry per axis of Fig. 4c and d: left (inches), first bar, bars between two tests, percent after the break of the axis, step of the ticks, label, tests: (test, samples (keys of HUMAN_TSV), title, classes)
    (0.79, 0, 2.4, 60, 10, 'haplotypes (%)', [('cmrg-1X', '38', 'CMRG, 1X, n = 38', QV), ('cmrg-2X', '38', 'CMRG, 2X, n = 38', QV), ('cmrg-5X', '38', 'CMRG, 5X, n = 38', QV), ('cmrg-hprc', '38', 'CMRG, 30X, n = 38', QV)]),
    (3.12, 0, 2.4, 85, 5, 'haplotypes (%)', [('cmrg-hgsvc', '63', 'CMRG, 30X, n = 63', QV), ('sv-hprc', '38', 'SV, 30X, n = 38', QV), ('sv-hgsvc', '63', 'SV, 30X, n = 63', QV)]),
    (5.44, 0, 0.6, 40, 20, 'haplotypes (%)', [('cmrg-new', '34', 'CMRG, 30X, n = 34', QV), ('sv-new', '57', 'SV, 30X, n = 57', QV)]),
    (5.44, 19.4, 0.6, 85, 5, 'sample-regions (%)', [('cmrg-new', '34', 'CMRG, 30X, n = 34, QV ratio', QVR), ('sv-new', '57', 'SV, 30X, n = 57, QV ratio', QVR)])]
INTROGRESSION = [('AIS#2#chrVI', None), ('AIS#2#chrVII', None), ('AIS#1#chrIV', 100000)]  # Fig. 5d: contig, bp shown (None: all)
REF = 'S288C#0'
FIG5_REFS = ['S288C#0', 'YPS138#0', 'CR85#0']  # Fig. 5a references, one per species
ZOOM_CHROM = 'chrVI'                 # Fig. 5a enlarged chromosome (its Ty2 element: ty2.bed), Fig. 5c left end
PGGB_LABEL = 'PGGB'                  # no options in figures (user, 2026-12-18); 06-graph.sh runs PGGB with -p 75 into graph/chrV/pggb since 2026-12-11
COST_STEPS = [  # Supp. Fig. S1a: label, step (align:ALIGNER/SPARSIFY/FORMAT, syng, or a name of steps.tsv)
    ('align, FastGA, all pairs', 'align:fastga/none/paf'),
    ('align, wfmash, all pairs', 'align:wfmash/none/paf'),
    ('align, wfmash, sparse, 2 nearest', 'align:wfmash/giant_0.99/paf'),
    ('align, wfmash, sparse, 5 nearest', 'align:wfmash/tree_5_2_0.05/paf'),
    ('SYNG index', 'syng'),
    ('impg index, FastGA PAF', 'index.fastga.none.paf'),
    ('query, CUP1', 'region.fastga.none.paf.CUP1.query.d25k'),
    ('partition, BED', f'graph.{GRAPH_INPUT}.partition.bed'),
    ('partition, graphs', f'graph.{GRAPH_INPUT}.partition.gfa'),
    ('lace', f'graph.{GRAPH_INPUT}.lace'),
    ('depth', 'fig5.fastga.none.paf.depth'),
    ('untangle, PHR', 'fig5.fastga.none.paf.untangle.phr'),
    ('map + genotype-infer, 30X', 'genotype.sim.30.map.pack+genotype.sim.30.infer'),
]

# One palette for all figures (dataviz reference palette, validated with validate_palette.js, light mode)
SERIES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2']
SPECIES_COLOR = {'Saccharomyces cerevisiae': SERIES[0], 'Saccharomyces paradoxus': SERIES[1], 'Saccharomyces kudriavzevii': SERIES[2], 'Saccharomyces eubayanus': SERIES[3]}
SEQ = plt.get_cmap('Blues')
GREY, INK = '#666666', '#191919'
FS, FN, FL, FT = 7.5, 7.3, 10.5, 8.5  # font sizes (pt at 7 in): text, notes and ticks, panel letters, titles; x 0.96 in print
plt.rcParams.update({'font.size': FS, 'axes.titlesize': FS, 'axes.labelsize': FS, 'xtick.labelsize': FN, 'ytick.labelsize': FN,
                     'legend.fontsize': FN, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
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
ROMAN = {k: r for k, r in enumerate('I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split(), 1)}
short = lambda sp: 'S. ' + sp.split()[1]

SPECIES = dict(tsv(f'input/{SUB}.species.tsv', header=False))
HAPS = [REF] + [h for h in SPECIES if h != REF]
NHAP, NSAMPLE = len(HAPS), len({h.split('#')[0] for h in HAPS})
NCER = sum(sp == 'Saccharomyces cerevisiae' for sp in SPECIES.values())
log(f'data {D}, output {OUT}, subset {SUB}: {NHAP} haplotypes of {NSAMPLE} samples, {NCER} S. cerevisiae; regions {REGIONS}')

def letter(ax, s, x=-0.02, y=1.03):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=FL, weight='bold', ha='right', va='bottom')
def placeholder(ax, title, note):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_linestyle((0, (3, 2))); s.set_edgecolor('#aaaaaa')
    ax.set_title(title, loc='left')
    wide = ax.get_position().width * ax.figure.get_figwidth() * 72 / (0.63 * FN)  # characters per line at FN pt
    ax.text(0.5, 0.5, textwrap.fill(note, int(wide), break_long_words=False, break_on_hyphens=False), transform=ax.transAxes, ha='center', va='center', color=GREY, fontsize=FN, style='italic')
    log(f'placeholder "{title}": {note}')
def save(fig, name, crop_top):  # crop_top: inches cut from the top, where the figure title was (the LaTeX caption holds it)
    path = os.path.join(OUT, f'{name}.pdf')
    w, h = fig.get_size_inches()
    fig.savefig(path, bbox_inches=Bbox.from_bounds(0, 0, w, h - crop_top)); plt.close(fig); log(f'wrote {path}, {w:.2f} x {h - crop_top:.2f} in ({crop_top} in cut from the top)')
def overlay(name, schema, top_in, fig_h):  # put a schema PDF, as vectors, full width with its top top_in inches below the page top
    out = os.path.join(OUT, f'{name}.pdf')
    page, sch = PdfReader(out).pages[0], PdfReader(schema).pages[0]
    sw, sh = float(sch.mediabox.width), float(sch.mediabox.height)
    sc = (W * 72 - 4) / sw
    page.merge_transformed_page(sch, Transformation().scale(sc).translate(2, fig_h * 72 - top_in * 72 - sh * sc))
    wr = PdfWriter(); wr.add_page(page); wr.write(out)
    log(f'{name}: schema {schema} ({sw:.1f} x {sh:.1f} pt) scaled by {sc:.4f} to {sw * sc / 72:.2f} x {sh * sc / 72:.2f} in; '
        f'smallest schema font 18 px (text, file icon labels) = {18 * 0.75 * sc:.2f} pt')
def axin(x, top, w, h):  # axes placed in inches from the left and the top of the current figure
    H_ = fig.get_figheight(); return fig.add_axes([x / W, 1 - (top + h) / H_, w / W, h / H_])
def kib_gb(x): return float(x) * 1024 / 1e9
def wall_s(x):  # GNU time wall clock: [h:]m:ss.ss
    p = [float(v) for v in x.split(':')]
    return sum(v * 60 ** i for i, v in enumerate(reversed(p)))

STEPS = {}
for r in tsv('steps.tsv', header=False):
    if r[0] in STEPS: log(f'steps.tsv: {r[0]} appears again (rerun), the last row is kept')
    STEPS[r[0]] = {'exit': int(r[1]), 'wall': float(r[2]), 'rss_gb': kib_gb(r[5])}
log(f'steps.tsv: {len(STEPS)} steps')

# Fig. 2: a how impg query works (vector overlay from experiments/fig2-schema), b-e one row per region
cands = {r[3]: r for r in tsv('region/candidates.bed', header=False)}
hrows = [r for r in tsv('region/haplotypes.tsv') if r['input'] == REGION_INPUT]
regrows = {r['candidate']: r for r in tsv('region/regions.tsv') if r['input'] == REGION_INPUT}
def ncopies(field):  # "G:N90/N80(range),G2:..." -> sum of N80
    return sum(int(m) for m in re.findall(r':\d+/(\d+)', field))
SA = 2.03  # inches of the schema band, Fig. 2a (schema 1.84 in tall)
H = 1.35 + SA + 1.9 * len(REGIONS)
fig = plt.figure(figsize=(W, H))
# columns b, c, d heatmap, d PCA, e with a spacer column before each (inches, scaled to fit): the gaps hold the tick labels
gs = fig.add_gridspec(len(REGIONS), 9, width_ratios=[0.65, 1.1, 0.85, 0.45, 0.65, 0.5, 0.5, 0.2, 0.6], left=0.105, right=0.865,
                      top=1 - (0.85 + SA) / H, bottom=0.95 / H, wspace=0, hspace=0.62)
HEAD = [(0, 'b', 'impg query: copies, identity'), (2, 'c', 'graph of the region'), (4, 'd', 'impg similarity'), (8, 'e', f'impg refine, {REFINE}')]
for i, name in enumerate(REGIONS):
    ctg, a, b = cands[name][0], int(cands[name][1]), int(cands[name][2])
    rows = {r['haplotype']: r for r in hrows if r['candidate'] == name}
    g = regrows[name]
    y = {h: k for k, h in enumerate(HAPS)}
    log(f'Fig. 2 {name} {ctg}:{a}-{b}: ' + '; '.join(f"{h} copies {ncopies(rows[h]['copies_in_impg_interval(N90/N80,identity_range)'])} "
        f"genome-wide {ncopies(rows[h]['copies_genome_wide(N90/N80,identity_range)'])} bp {rows[h]['merged_bp']} id {rows[h]['d0_paf_identity']} "
        f"spans {rows[h]['refine_spans_both_ends']}" for h in HAPS))
    # b: copies and identity
    ax = fig.add_subplot(gs[i, 0])
    cin = [ncopies(rows[h]['copies_in_impg_interval(N90/N80,identity_range)']) for h in HAPS]
    call = [ncopies(rows[h]['copies_genome_wide(N90/N80,identity_range)']) for h in HAPS]
    ax.barh(range(NHAP), cin, color=[SPECIES_COLOR[SPECIES[h]] for h in HAPS], height=0.7)
    ax.scatter(call, range(NHAP), s=9, facecolor='none', edgecolor=INK, linewidth=0.5, zorder=3, clip_on=False)
    xmax = max(call + cin) + 0.5
    for k, h in enumerate(HAPS):
        idn = rows[h]['d0_paf_identity']
        lab = 'query' if h == REF else ('none' if rows[h]['merged_intervals'] == '0' else f'{100 * float(idn):.1f}%')
        ax.text(1.04, k, lab, va='center', fontsize=FN, color=GREY, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.text(1.04, -1.1, 'identity', va='bottom', fontsize=FN, color=GREY, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.set_ylim(NHAP - 0.5, -0.5); ax.set_xlim(0, xmax)
    ax.set_xlabel(f'{name} copies')
    ax.set_title(f'{name}: {REF.split("#")[0]} {ctg.split("#")[-1]}:{a / 1e3:,.0f}-{b / 1e3:,.0f} kb', loc='left', x=-0.5, y=1.1, fontsize=FT, weight='bold')
    # c: graph of the region, path depth along the node order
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
    ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.set_xlabel('graph position (kb, node order)')
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, ticks=[1, top])
    cb.set_label('visits per path', fontsize=FN, labelpad=1); cb.outline.set_linewidth(0.4)
    ax.set_title(f"{int(g['gfa_S']):,} nodes, {int(g['gfa_bp']):,} bp, {g['gfa_P']} paths", loc='left', fontsize=FN, color=GREY)
    log(f"Fig. 2c {name}: graph {g['gfa_S']} segments {g['gfa_bp']} bp {g['gfa_P']} paths, max path depth in a bin {vmax:.2f}")
    # d: pairwise identity and PCA (impg similarity)
    sim = {(r['group.a'], r['group.b']): float(r['estimated.identity']) for r in tsv(f'region/{REGION_INPUT}/{name}.similarity.tsv')}
    present = [h for h in HAPS if (h, h) in sim]
    ax = fig.add_subplot(gs[i, 4])
    m = [[sim.get((p, q), float('nan')) for q in present] for p in present]
    lo = min(v for row in m for v in row)
    im = ax.imshow(m, cmap='Blues', vmin=lo, vmax=1, interpolation='nearest'); ax.set_anchor('W')
    ax.set_xticks([]); ax.set_yticks([])
    for k, h in enumerate(present):
        ax.add_patch(Rectangle((-1.6, k - 0.5), 0.9, 1, color=SPECIES_COLOR[SPECIES[h]], clip_on=False))
        ax.add_patch(Rectangle((k - 0.5, len(present) - 0.5 + 0.7), 1, 0.9, color=SPECIES_COLOR[SPECIES[h]], clip_on=False))
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.07, pad=0.12, ticks=[lo, 1], format='%.2f')
    cb.set_label('pairwise identity', fontsize=FN, labelpad=1); cb.outline.set_linewidth(0.4)
    ax.set_title(f'{len(present)} haplotypes', loc='left', fontsize=FN, color=GREY)
    log(f'Fig. 2d {name}: {len(present)} haplotypes in the similarity table, identity {lo:.4f} to 1')
    ax = fig.add_subplot(gs[i, 6])
    pcs = collections.defaultdict(dict)
    for r in tsv(f'region/{REGION_INPUT}/{name}.pca.tsv'): pcs[r['group']][int(r['PC.rank'])] = float(r['PC.value'])
    for h, v in pcs.items():
        ax.scatter(v[1], v[2], s=14, color=SPECIES_COLOR[SPECIES[h]], edgecolor='white', linewidth=0.4, zorder=3)
    left = pcs[REF][1] < sum(v[1] for v in pcs.values()) / len(pcs)  # label on the side away from the y axis
    ax.annotate(REF.split('#')[0], (pcs[REF][1], pcs[REF][2]), xytext=(4 if left else -4, 0), textcoords='offset points', fontsize=FN, ha='left' if left else 'right', va='center')
    ax.set_xlabel('PC1'); ax.set_ylabel('PC2', labelpad=0); ax.margins(0.15)
    ax.xaxis.set_major_locator(MaxNLocator(2)); ax.yaxis.set_major_locator(MaxNLocator(4))
    log(f'Fig. 2d {name} PCA: ' + '; '.join(f'{h} {v[1]:.3f},{v[2]:.3f}' for h, v in pcs.items()))
# e: refine, aligned pieces of each haplotype on the region before (top) and after (bottom), filled if the haplotype spans both ends
pc = collections.defaultdict(list)
for r in tsv(f'region/{REGION_INPUT}/{REFINE}.refine.pieces.paf', header=False): pc[hap(r[0])].append((int(r[7]) / 1e3, int(r[8]) / 1e3))
rctg, rs, re_, rname, nold, nnew = tsv(f'region/{REGION_INPUT}/{REFINE}.refine.tsv', header=False)[0][:6]; old = [int(x) / 1e3 for x in rname.rsplit(':', 1)[1].split('-')]
for i, (when, f, (s, e), n) in enumerate((('before', 'before', old, nold), ('after', 'support', (int(rs) / 1e3, int(re_) / 1e3), nnew))):
    ax = fig.add_subplot(gs[i, 8]); span = {hap(r[0]) for r in tsv(f'region/{REGION_INPUT}/{REFINE}.refine.{f}.bed', header=False)}
    if len(span) != int(n): sys.exit(f'Fig. 2e: {len(span)} haplotypes in {REFINE}.refine.{f}.bed, {n} in {REFINE}.refine.tsv')
    ax.axvspan(s, e, color='#e4e4e4', linewidth=0, zorder=0)
    for k, h in enumerate(HAPS):
        c = SPECIES_COLOR[SPECIES[h]]
        for x0, x1 in pc[h]: ax.barh(k, x1 - x0, left=x0, height=0.62, color=c if h in span else 'white', edgecolor=c, linewidth=0.6)
        if h == REF: ax.barh(k, e - s, left=s, height=0.62, color='#d9d9d9', edgecolor=GREY, hatch='/////', linewidth=0.5)
    ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.yaxis.tick_right(); ax.set_ylim(NHAP - 0.5, -0.5); ax.set_xlim(old[0] - 3, old[1] + 3)
    ax.set_xticks([50, 60]); ax.set_xlabel(f'{REF.split("#")[0]} {rctg.split("#")[-1]} (kb)')
    ax.set_title(f'{when}: {s:.1f} to {e:.1f} kb,\n{n} of {NHAP - 1} span both ends', loc='left', fontsize=FN, color=GREY)
    log(f'Fig. 2e {REFINE} {when}: {s} to {e} kb, {n} span both ends: ' + ' '.join(sorted(span)))
for col, l, t in HEAD:
    x0 = gs[0, col].get_position(fig).x0
    fig.text(x0 - 0.012, 1 - (0.42 + SA) / H, l, fontsize=FL, weight='bold', ha='right', va='bottom')
    fig.text(x0, 1 - (0.42 + SA) / H, t, fontsize=FS, ha='left', va='bottom')
fig.text(0.012, 1 - 0.36 / H, 'a', fontsize=FL, weight='bold', ha='left', va='bottom')
fig.text(0.035, 1 - 0.36 / H, 'how impg query works', fontsize=FS, ha='left', va='bottom')
fig.legend(handles=[Patch(color=c, label=short(s)) for s, c in SPECIES_COLOR.items() if s in SPECIES.values()] +
           [Patch(color=GREY, label='b: copies inside the impg region'),
            Line2D([], [], marker='o', linestyle='', markerfacecolor='none', markeredgecolor=INK, markersize=3.5, label='b: copies anywhere (identity >= 0.80)'),
            Patch(facecolor='white', edgecolor=GREY, label='e: hollow, does not span both ends'),
            Patch(facecolor='#d9d9d9', edgecolor=GREY, hatch='/////', label=f'e: the region itself ({REF}), not counted')],
           loc='lower center', bbox_to_anchor=(0.5, 0), ncol=3, frameon=False, handlelength=1, columnspacing=1.5)
T2 = 0.2  # inches cut from the top, no figure title
save(fig, 'fig2-region', T2)
overlay('fig2-region', QUERY_PDF, 0.4 - T2, H - T2)  # Fig. 2a, full width under its letter

# Fig. 3: a workflow schema (vector overlay from experiments/fig3-schema), b partitions of one chromosome in every input,
# c graph variability, d-e placeholders
fai = [r for r in tsv(f'input/{SUB}.fa.fai', header=False)]
clen = {r[0]: int(r[1]) for r in fai}
pat = re.compile(rf'#{GRAPH_CHROM}(_\d+)?$')
ctgs = [c for h in HAPS for c in clen if hap(c) == h and pat.search(c)]
SCHEMA_TOP = 0.42  # inches below the top of the page
SCHEMA_DROP = 0.12  # inches the Fig. 3a schema lost (418 px tall, was 440): everything below it moves up by this
C_UP = 0.1  # inches c-e move up into the gap under the b legend, so the page prints at scale >= 0.89 (7.3 pt notes >= 6.5 pt)
H3 = 9.3 - SCHEMA_DROP - C_UP
yf = lambda inch: 1 - (inch - (SCHEMA_DROP if inch > SCHEMA_TOP + 0.5 else 0) - (C_UP if inch > 6.3 else 0)) / H3  # figure fraction from inches below the top (old layout)
fig = plt.figure(figsize=(W, H3))
fig.text(0.005, yf(SCHEMA_TOP), 'a', fontsize=FL, weight='bold', va='bottom')
fig.text(0.03, yf(SCHEMA_TOP), 'from the inputs to one graph and one VCF of all sequences', fontsize=FS, va='bottom')
# b: regions of the chrV contigs per wfmash set, with the bp-pair agreement with all pairs: of the pairs of bp (of all sequences)
# that all pairs puts in one region, the % that the set also puts in one region (sum n_PQ^2 / sum n_P^2, n_PQ = bp in region P of all
# pairs and region Q of the set); right: the translocated contig coloured by the chromosome of its region partners
gsa = fig.add_gridspec(1, len(PARTITION_INPUTS) + 2, width_ratios=[1] * len(PARTITION_INPUTS) + [0.12, 1.45], left=0.155, right=0.985, top=yf(3.55), bottom=yf(5.75), wspace=0.08)
xmax = max(clen[c] for c in ctgs) / 1e6 * 1.02
pparts = {inp: tsv(f'graph/{inp}/partitions.bed', header=False) for inp, _ in PARTITION_INPUTS}
def agree(ref, x):  # bp pairs in one region of ref that are also in one region of x
    n, iv = collections.Counter(), collections.defaultdict(list)
    for c, a_, b_, q in ((p[0], int(p[1]), int(p[2]), p[3]) for p in x): iv[c].append((a_, b_, q))
    for c, a_, b_, p_ in ((p[0], int(p[1]), int(p[2]), p[3]) for p in ref):
        for u, v, q in iv[c]:
            if min(b_, v) > max(a_, u): n[(p_, q)] += min(b_, v) - max(a_, u)
    P = collections.Counter()
    for (p_, _), k in n.items(): P[p_] += k
    return sum(k * k for k in n.values()) / sum(k * k for k in P.values())
for i, (inp, name) in enumerate(PARTITION_INPUTS):
    ax = fig.add_subplot(gsa[0, i])
    ax.set_ylim(len(ctgs) - 0.5, -0.5); ax.set_xlim(0, xmax); ax.set_yticks(range(len(ctgs)))
    ax.set_yticklabels(ctgs if i == 0 else [])
    ax.set_xlabel('position (Mb)'); ax.set_xticks([0, 0.2, 0.4])
    if i == 0: letter(ax, 'b', x=-0.8, y=1.17); ax.text(-0.66, 1.17, PARTITION_INPUTS[0][1].split(', ')[0], transform=ax.transAxes, fontsize=FS, va='bottom')
    parts = pparts[inp]
    inseq = {p[0] for p in parts}
    st = tsv(f'graph/{inp}/partition.stats.tsv')[0]
    order = list(dict.fromkeys(p[3] for p in sorted((p for p in parts if p[0] == f'{REF}#{GRAPH_CHROM}'), key=lambda p: int(p[1]))))
    linked = collections.Counter()
    for k, c in enumerate(ctgs):
        if not any(hap(s) == hap(c) for s in inseq):
            ax.text(xmax / 2, k, 'not in input', ha='center', va='center', fontsize=FN, color=GREY, style='italic'); continue
        ax.add_patch(Rectangle((0, k - 0.32), clen[c] / 1e6, 0.64, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
        for p in parts:
            if p[0] != c: continue
            s, e = int(p[1]) / 1e6, int(p[2]) / 1e6
            if p[3] in order:
                j = order.index(p[3]); linked[c] += int(p[2]) - int(p[1])
                ax.add_patch(Rectangle((s, k - 0.32), e - s, 0.64, color=SEQ(0.75) if j % 2 == 0 else SEQ(0.4), linewidth=0))
                if e - s > 0.12: ax.text((s + e) / 2, k, p[3], ha='center', va='center', fontsize=FN, color='white' if j % 2 == 0 else INK)  # bars of 0.12 Mb hold 3 digits at FN
            else:
                ax.add_patch(Rectangle((s, k - 0.32), e - s, 0.64, color='#d9d9d9', linewidth=0))
    nlink = sum(linked[c] > 0 for c in ctgs if c != f'{REF}#{GRAPH_CHROM}')
    ag = agree(pparts[PARTITION_INPUTS[0][0]], parts)
    ax.set_title(f"{name.split(', ', 1)[1]}\n{int(st['partitions'])} regions\n{int(st['uncovered_bp']):,} bp in none\n"
                 + ('reference' if i == 0 else f'{100 * ag:.1f}% as all pairs'), loc='left', fontsize=FN)
    log(f"Fig. 3b {inp}: {st['partitions']} regions, {st['uncovered_bp']} bp in none, {st['bp_in_2plus_partitions']} bp in 2+; bp-pair agreement with "
        f"{PARTITION_INPUTS[0][0]} {ag:.4f}; {nlink} other {GRAPH_CHROM} contigs share a region with {REF}; {REF} {GRAPH_CHROM} regions {order}; bp in those regions per contig {dict(linked)}")
fig.legend(handles=[Patch(color=SEQ(0.75), label=f'region that holds part of {REF} {GRAPH_CHROM} (id; shade alternates along {REF.split("#")[0]})'),
                    Patch(color='#d9d9d9', label='other regions')], loc='upper left', bbox_to_anchor=(0.155, yf(6.1)), ncol=2, frameon=False, fontsize=FN)
tc, ch1, ch2, (ty0, ty1) = TRANSLOC
ax = fig.add_axes([gsa[0, -1].get_position(fig).x0, yf(4.85), gsa[0, -1].get_position(fig).width, 1.1 / H3])
L = clen[tc] / 1e3
for j, (inp, name) in enumerate(PARTITION_INPUTS):
    mem = collections.defaultdict(collections.Counter)
    for p in pparts[inp]:
        if p[0] != tc: mem[p[3]][re.sub(r'_\d+$', '', p[0].split('#')[2])] += int(p[2]) - int(p[1])
    y = 1.6 * j
    ax.add_patch(Rectangle((0, y - 0.3), L, 0.6, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
    for p in sorted((p for p in pparts[inp] if p[0] == tc), key=lambda p: int(p[1])):
        s, e = int(p[1]) / 1e3, int(p[2]) / 1e3; top = mem[p[3]].most_common(1)
        col = CHR_COLOR.get(top[0][0], '#d9d9d9') if top else '#d9d9d9'
        ax.add_patch(Rectangle((s, y - 0.3), e - s, 0.6, color=col, linewidth=0)); ax.plot([s, s], [y - 0.3, y + 0.3], color='white', linewidth=0.8)
        log(f"Fig. 3b translocation {inp} {tc}:{p[1]}-{p[2]} region {p[3]}: partners bp by chromosome {dict(mem[p[3]].most_common(3))}")
    ax.text(0, y - 0.42, name.split(', ', 1)[1], ha='left', va='bottom', fontsize=FN)
    ax.plot([(ty0 + ty1) / 2e3], [y + 0.5], marker='^', markersize=4, color=INK, linewidth=0)
ax.set_xlim(0, L); ax.set_ylim(1.6 * len(PARTITION_INPUTS) - 0.9, -0.9); ax.set_yticks([]); ax.spines['left'].set_visible(False)
ax.set_xlabel(f'position on {tc} (kb)')
ax.set_title(f'translocation: {hap(tc)} contig\nof {ch1} + {ch2}', loc='left', fontsize=FN)
ax.legend(handles=[Patch(color=CHR_COLOR[ch1], label=f'region with {ch1}'), Patch(color=CHR_COLOR[ch2], label=f'region with {ch2}'),
                   Line2D([], [], color=INK, marker='^', markersize=4, linewidth=0, label=f'Ty at the junction ({(ty1 - ty0) / 1e3:.1f} kb)')], loc='upper left', bbox_to_anchor=(0, -0.38), ncol=1, frameon=False, fontsize=FN, handlelength=1, borderaxespad=0)
# c left, spacer (tick labels), c right, spacer, d-e (inches, scaled to fit)
gsc = fig.add_gridspec(1, 5, width_ratios=[2.6, 0.72, 0.95, 0.45, 1.6], left=0.07, right=0.985, top=yf(6.8), bottom=yf(8.25), wspace=0)
# c: node sharing along S288C chrV (left) and private bp per haplotype (right)
GV = [('impg', f'impg graph, {GRAPH_CHROM}'), ('pggb', f'{PGGB_LABEL}, {GRAPH_CHROM}'), ('laced', 'laced, ' + dict(PARTITION_INPUTS)[GRAPH_INPUT].split(', ', 1)[1])]
sub = gsc[0, 0].subgridspec(len(GV), 1, hspace=0.75)
gvw = {g: tsv(f'graph/var/{g}.windows.tsv') for g, _ in GV}
nh = int(gvw['impg'][0]['haplotypes'])
shcol = [SEQ(0.12 + 0.88 * (k - 1) / (nh - 1)) for k in range(1, nh + 1)]
for j, (g, lab) in enumerate(GV):
    ax = fig.add_subplot(sub[j, 0])
    tot = collections.Counter()
    for w in gvw[g]:
        s, e = int(w['start']) / 1e6, int(w['end']) / 1e6; base, wl = 0.0, int(w['end']) - int(w['start'])
        for k in range(1, nh + 1):
            v = int(w[f'h{k}']); tot[k] += v
            ax.bar(s, v / wl, width=e - s, bottom=base, align='edge', color=shcol[k - 1], edgecolor='white', linewidth=0.3); base += v / wl
    allbp = sum(tot.values()); mean = sum(k * v for k, v in tot.items()) / allbp
    ax.set_xlim(0, max(int(w['end']) for w in gvw[g]) / 1e6); ax.set_ylim(0, 1); ax.set_yticks([0, 1])
    ax.set_title(f'{lab}: mean {mean:.1f}, {100 * tot[nh] / allbp:.0f}% in all {nh}', loc='left', fontsize=FN, pad=2)
    if j < len(GV) - 1: ax.set_xticklabels([])
    else: ax.set_xlabel(f'position on {REF} {GRAPH_CHROM} (Mb)')
    if j == 1: ax.set_ylabel(f'fraction of {REF.split("#")[0]} bp per 100 kb')
    if j == 0: letter(ax, 'c', x=-0.07, y=1.45)
    log(f'Fig. 3c {g}: {REF} {GRAPH_CHROM} {allbp} bp, mean haplotypes per base {mean:.2f}, bp by sharing ' + ', '.join(f'{k}:{tot[k]}' for k in range(1, nh + 1)))
p0 = gsc[0, 0].get_position(fig)
cax = fig.add_axes([p0.x0, yf(9.07), p0.width * 0.5, 0.1 / H3])
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=ListedColormap(shcol), norm=BoundaryNorm([k + 0.5 for k in range(nh + 1)], nh)), cax=cax, orientation='horizontal', ticks=sorted({1, nh // 3, nh // 2, 3 * nh // 4, nh}))
cb.set_label('haplotypes that share the node', fontsize=FN, labelpad=1); cb.outline.set_linewidth(0.4); cax.xaxis.set_label_position('top')
ax = fig.add_subplot(gsc[0, 2])
gvh = {g: {r['haplotype']: r for r in tsv(f'graph/var/{g}.haplotypes.tsv')} for g, _ in GV}
for j, ((g, lab), mk) in enumerate(zip(GV, ['o', 's', 'D'])):
    xs = [100 * int(gvh[g][h]['private_bp']) / int(gvh[g][h]['path_bp']) for h in HAPS]
    ax.scatter(xs, [k + (j - 1) * 0.22 for k in range(NHAP)], s=10, marker=mk, color=SERIES[[0, 1, 6][j]], label=lab, zorder=3, linewidth=0)
    log(f'Fig. 3c {g} private % of {GRAPH_CHROM} path bp: ' + ', '.join(f'{h} {x:.2f}' for h, x in zip(HAPS, xs)))
ax.set_yticks(range(NHAP)); ax.set_yticklabels(HAPS); ax.set_ylim(NHAP - 0.5, -0.5)
ax.set_xlabel(f'private bp\n(% of {GRAPH_CHROM} path)'); ax.grid(axis='y', color='#eeeeee', linewidth=0.5)
ax.set_title('private bp per haplotype', loc='right')
fig.legend(*ax.get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(p0.x0 + p0.width * 0.58, yf(8.72)), ncol=1, frameon=False, fontsize=FN, handletextpad=0.2, borderaxespad=0)  # right of the colorbar
regs = tsv('region/regions.tsv')
nfail = sum(r['vcf_snv'] == 'NA' for r in regs)
lc = tsv(f'graph/{GRAPH_INPUT}/laced.check.tsv')[0]
xd = gsc[0, 4].get_position(fig).x0  # d and e: axes placed in inches below the top
log(f"Fig. 3d: laced graph ({GRAPH_INPUT}) {lc['paths_equal']} of {lc['paths']} paths spell their sequence")
if nfail: sys.exit(f'Fig. 3e: impg gfa2vcf has no VCF for {nfail} of {len(regs)} region graphs')
VT = [('snv', 'SNV'), ('indel', 'indel'), ('other', 'other')]
ax = fig.add_axes([xd, yf(7.1), 0.985 - xd, 0.3 / H3]); letter(ax, 'd', x=-0.08, y=1.75)  # Fig. 3d: impg graph vs PGGB on REF_HAP chrV, strict level (vcfwave)
st = tsv(f'graph/{GRAPH_CHROM}/strict/strict.tsv', header=False)  # two tables, each with a 'level' header row
hd = [k for k, r in enumerate(st) if r[0] == 'level'] + [len(st)]
if len(hd) != 3: sys.exit(f'Fig. 3d: strict.tsv has {len(hd) - 1} header rows, expected 2')
site = {(r[0], r[1]): dict(zip(st[hd[0]], r)) for r in st[hd[0] + 1:hd[1]]}
hev = {(r[0], r[1]): dict(zip(st[hd[1]], r)) for r in st[hd[1] + 1:hd[2]]}
VS = [('snv', 'SNV'), ('indel', 'indel')]
for i, (t, lab) in enumerate(VS):
    r = site[('strict', t)]; a, sh, b = (int(r[k]) for k in ('only_impg', 'shared', 'only_pggb'))
    for x0, w, c in ((0, a, SERIES[0]), (a, sh, GREY), (a + sh, b, SERIES[1])): ax.barh(i, w / 1e3, left=x0 / 1e3, height=0.6, color=c, linewidth=0)
    log(f"Fig. 3d {GRAPH_CHROM} strict {t}: impg {r['impg']} PGGB {r['pggb']} shared {sh} only impg {a} only PGGB {b}")
ax.set_yticks(range(len(VS))); ax.set_yticklabels([l for _, l in VS]); ax.set_ylim(len(VS) - 0.5, -0.5)
ax.set_xlabel(f'{GRAPH_CHROM} VCF records (thousands)', labelpad=1)
ax.set_title('impg graph vs PGGB', loc='left', pad=13)
ax.legend(handles=[Patch(color=SERIES[0], label='impg only'), Patch(color=GREY, label='shared'), Patch(color=SERIES[1], label='PGGB only')],
          loc='lower left', bbox_to_anchor=(-0.2, 1.0), ncol=3, frameon=False, fontsize=FN, handlelength=0.8, columnspacing=0.6, handletextpad=0.3, borderaxespad=0.1)
for j, m in enumerate(('precision', 'recall')):  # both graphs against the variants of minimap2 asm20 alignments (rtg vcfeval per haplotype)
    ax = fig.add_axes([xd + j * (0.985 - xd) * 0.54, yf(7.72), (0.985 - xd) * 0.46, 0.2 / H3])
    for k, (tool, lv, mk) in enumerate((('impg', 'ti', 'o'), ('PGGB', 'tp', 's'))):
        v = [float(hev[(lv, t)][m]) for t, _ in VS]; ax.scatter(v, range(len(VS)), s=12, marker=mk, color=SERIES[k], linewidth=0, zorder=3, clip_on=False)
        log(f'Fig. 3d {m} against minimap2 asm20, {tool}: ' + ', '.join(f'{l} {x:.4f}' for x, (_, l) in zip(v, VS)))
    ax.set_xlim(0.965, 1); ax.set_xticks([0.97, 0.985, 1]); ax.set_xticklabels(['0.97', '', '1']); ax.set_ylim(len(VS) - 0.5, -0.5); ax.set_yticks(range(len(VS))); ax.set_yticklabels([l for _, l in VS] if j == 0 else []); ax.grid(axis='y', color='#eeeeee', linewidth=0.5)
    ax.set_title(m, loc='left', pad=1.5, fontsize=FN)
fig.text((xd + 0.985) / 2, yf(7.96), 'against the minimap2 variants', fontsize=FS, ha='center', va='center')
ax = fig.add_axes([xd, yf(8.97), 0.985 - xd, 0.55 / H3]); letter(ax, 'e', x=-0.08, y=1.45)  # Fig. 3e: impg gfa2vcf records of each Fig. 2 region graph
er = [r for r in regs if r['input'] == REGION_INPUT]
for i, r in enumerate(er):
    x0 = 0
    for j, (t, _) in enumerate(VT): ax.barh(i, int(r[f'vcf_{t}']), left=x0, height=0.6, color=SERIES[[2, 3, 6][j]], linewidth=0); x0 += int(r[f'vcf_{t}'])
    log(f"Fig. 3e {REGION_INPUT} {r['candidate']} ({int(r['region_bp']):,} bp): " + ', '.join(f"{t} {r[f'vcf_{t}']}" for t, _ in VT))
ax.set_yticks(range(len(er))); ax.set_yticklabels([r['candidate'] for r in er]); ax.set_ylim(len(er) - 0.5, -0.5)
ax.set_xlabel('VCF records', labelpad=1)
ax.set_title('variants of each region', loc='left', pad=13)
ax.legend(handles=[Patch(color=SERIES[[2, 3, 6][j]], label=l) for j, (_, l) in enumerate(VT)], loc='lower left', bbox_to_anchor=(-0.2, 1.0), ncol=3, frameon=False, fontsize=FN, handlelength=0.8, columnspacing=0.6, handletextpad=0.3, borderaxespad=0.1)
T3 = 0.22  # inches cut from the top, no figure title
save(fig, 'fig3-graph', T3)
overlay('fig3-graph', SCHEMA_PDF, SCHEMA_TOP + 0.04 - T3, H3 - T3)  # Fig. 3a, full width under its letter

# Fig. 4: a simulated reads, b public reads along the chromosomes, c human tests against COSIGT and Locityper
summ = {r['sample']: r for r in tsv('genotype/score/summary.tsv')}
refbp = sum(int(r[2]) - int(r[1]) for r in tsv('region/tiles.bed', header=False))
def depth_x(sample):
    rs = tsv(f'genotype/{sample}.readstats.tsv', header=False)[0]
    return int(rs[1]) / refbp
TOP4, PITCH = 3.62, 0.108  # inches: top of c and d, height of one bar
H4 = TOP4 + 33.2 * PITCH + 0.76  # 33.2 bars from the first title to the last axis
fig = plt.figure(figsize=(W, H4))
ax = axin(0.525, 0.79, 1.95, 1.683)
samples = sorted((s for s in summ if s.startswith('sim.')), key=lambda s: int(s.split('.')[1])) + [GENOTYPE_SAMPLE]
cols = [('both_correct', SEQ(0.85), 'both correct'), ('one_correct', SEQ(0.45), 'one correct'), ('none_correct', '#d9d9d9', 'none correct'),
        ('not_two_phases', '#ababab', 'one phase'), ('no_call', '#ffffff', 'no call')]  # every scored status of genotype_score.py
wbp = collections.defaultdict(collections.Counter)
for w in tsv('genotype/score/windows.tsv'):  # a base counts for a haplotype only where the called sequence covers it
    c, L, b, o = wbp[w['sample']], int(w['window_bp']), int(w['both_bp']), int(w['one_bp'])
    if w['status'] in ('both_correct', 'one_correct', 'none_correct'): c['both_correct'] += b; c['one_correct'] += o; c['none_correct'] += L - b - o
    else: c[w['status']] += L
for k, sname in enumerate(samples):
    r, base, sc = summ[sname], 0, sum(wbp[sname][key] for key, _, _ in cols)
    if sc != int(r['scored_bp']) or wbp[sname]['both_correct'] != int(r['both_correct_bp']):
        sys.exit(f"{sname}: windows.tsv gives {sc} scored bp and {wbp[sname]['both_correct']} both-correct bp, summary.tsv {r['scored_bp']} and {r['both_correct_bp']}")
    for key, c, _ in cols:
        v = wbp[sname][key] / sc; ax.bar(k, v, bottom=base, color=c, width=0.7, edgecolor='white' if key != 'no_call' else '#999999', linewidth=0.5, hatch='////' if key == 'no_call' else None); base += v
    ax.text(k, 1.02, f"{wbp[sname]['both_correct'] / sc:.2f}", ha='center', fontsize=FN)
    log(f"Fig. 4a {sname}: {depth_x(sname):.1f}X, scored bp {sc}: both {wbp[sname]['both_correct']} ({wbp[sname]['both_correct'] / sc:.4f}), "
        f"one {wbp[sname]['one_correct']} ({wbp[sname]['one_correct'] / sc:.4f}), none {wbp[sname]['none_correct']} ({wbp[sname]['none_correct'] / sc:.4f}), "
        f"one phase {wbp[sname]['not_two_phases']}, no call {wbp[sname]['no_call']} ({wbp[sname]['no_call'] / sc:.4f})")
ax.set_xticks(range(len(samples)))
ax.set_xticklabels([f"{depth_x(s):.0f}X" for s in samples[:-1]] + [f"{GENOTYPE_SAMPLE.split('.')[1]}\n{depth_x(GENOTYPE_SAMPLE):.0f}X"])
ax.axvline(len(samples) - 1.5, color='#bbbbbb', linewidth=0.5)
ax.set_ylim(0, 1.1); ax.set_ylabel('fraction of window bp'); ax.set_xlabel('read depth')
truth = summ[samples[0]]['true_haplotypes'].split(',')[0].split('#')[0]
ax.set_title(f'simulated ({truth} left out) | public;\nnumber: both correct', loc='left')
ax.legend(handles=[Patch(facecolor=c, edgecolor='#999999' if key == 'no_call' else c, hatch='////' if key == 'no_call' else None, label=l) for key, c, l in cols if any(wbp[x][key] for x in samples)], loc='upper left', bbox_to_anchor=(-0.17, -0.25), ncol=2, frameon=False, handlelength=0.8, columnspacing=0.6)
letter(ax, 'a', x=-0.17)
ax = axin(3.15, 0.79, 3.78, 1.683)
refctg = [c for c in clen if hap(c) == REF and not c.endswith('chrMT')]
y = {c: k for k, c in enumerate(refctg)}
panel = [h for h in HAPS if SPECIES[h] == 'Saccharomyces cerevisiae']
hcol = {h: SERIES[k] for k, h in enumerate(panel)}
drawn, skipped, bp = set(), {}, collections.Counter()
for r in tsv('genotype/score/rows.tsv'):
    if r['sample'] != GENOTYPE_SAMPLE: continue
    win, c = r['window'], r['window'].rsplit(':', 1)[0]
    if c not in y: skipped[win] = c; continue
    drawn.add(win)
    for s, e in (map(int, x.split('-')) for x in r['covered'].split(',') if x):  # white where the called sequence does not cover the window
        bp[r['haplotype']] += e - s
        ax.add_patch(Rectangle((s / 1e6, y[c] - 0.38 + 0.4 * int(r['phase'])), (e - s) / 1e6, 0.36, color=hcol[r['haplotype']], linewidth=0))
for c in refctg: ax.add_patch(Rectangle((0, y[c] - 0.38), clen[c] / 1e6, 0.76, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
ax.set_yticks(range(len(refctg))); ax.set_yticklabels([c.split('#')[-1] for c in refctg]); ax.set_ylim(len(refctg) - 0.5, -0.5)
ax.set_xlim(0, max(clen[c] for c in refctg) / 1e6 * 1.01); ax.set_xlabel(f'position on {REF} (Mb)')
true = summ[GENOTYPE_SAMPLE]['true_haplotypes']
ax.set_title(f"{GENOTYPE_SAMPLE.split('.')[1]} reads, {len(panel)}-haplotype SYNG panel,\ntwo called haplotypes per window (true: {true});\n"
             f"both correct on {float(summ[GENOTYPE_SAMPLE]['both_correct_bp_fraction']):.2f} of the bp", loc='left')
ax.legend(handles=[Patch(color=hcol[h], label=h) for h in panel], loc='upper left', bbox_to_anchor=(-0.13, -0.2), frameon=False, ncol=len(panel), fontsize=FN, handlelength=0.8, columnspacing=1)
letter(ax, 'b', x=-0.05)
log(f'Fig. 4b {GENOTYPE_SAMPLE}: {len(drawn)} windows drawn on {REF}, {len(skipped)} windows not drawn, on {dict(collections.Counter(skipped.values()))}; bp per called haplotype (two phases) {dict(bp)}')
# c, d: human tests, stacked bars: haplotypes by quality value (QV), and sample-regions by the QV of the called pair over the QV of the best pair
hum = tsv(HUMAN_TSV) + tsv(HUMAN_PAIRS); human = {(r['test'], r['people'], r['method']): r for r in hum}
if len(human) != len(hum): sys.exit(f'{HUMAN_TSV}, {HUMAN_PAIRS}: {len(hum)} rows, but {len(human)} different test, people, method')
for x, top, gap, lo, step, label, tests in HUMAN:
    rows = [[(l, human.get((t, p, m + '.80a4638')) or human.get((t, p, m + '.5fac78a')) or human[(t, p, m)]) for m, l in HUMAN_TOOLS] + ([('best pair', human[(t, p, 'best.pair')])] if cls is QV and (t, p, 'best.pair') in human else []) for t, p, _, cls in tests]  # FastGA and wfmash: read pairs (impg 80a4638), SYNG: the row with corrected haplotype names (impg PR 471) where the table has it
    h = sum(1.4 + len(rs) + gap for rs in rows) - gap + 0.4; ax = axin(x, TOP4 + top * PITCH, 1.46, h * PITCH); ax.set_xlim(0, 1); ax.set_ylim(h, 0); y, names = 0, {}
    at = lambda v: 0.1 + 0.9 * (v - lo) / (100 - lo)  # place of a percent on the broken axis: 0, break, lo to 100
    for (t, p, title, cls), rs in zip(tests, rows):
        if len({(r['haplotypes'], r['sample_regions'], r['best_high_qv']) for _, r in rs}) != 1: sys.exit(f'Fig. 4 {t} {p}: the programs differ in haplotypes, regions or best pair: {rs}')
        n = int(rs[0][1]['haplotypes' if cls is QV else 'sample_regions']); ax.text(0, y + 1.25, title, va='bottom')
        for j, (lab, r) in enumerate(rs):
            v, yb = [sum(int(r[c]) for c in cs.split()) for cs, _, _ in cls], y + 1.9 + j; names[yb] = lab
            if sum(v) + (2 * int(r['no_call']) if cls is QV else 0) != n or 100 * v[0] / n <= lo: sys.exit(f'Fig. 4 {t} {p} {lab}: classes {v}, no call {r["no_call"]}, not {n}, or a first class under {lo}%')
            for i in reversed(range(len(v))): ax.barh(yb, at(100 * sum(v[:i + 1]) / n), height=0.84, color=cls[i][1], linewidth=0)  # longest first, so that no white line shows between two classes
            ax.plot([0.04, 0.07], [yb + 0.42, yb - 0.42], color='white', linewidth=1.4, solid_capstyle='butt')
            log(f"Fig. 4 {title}, {r['method']}: " + ', '.join(f'{l} {c} ({100 * c / n:.2f}%)' for (_, _, l), c in zip(cls, v)) + f' of {n}')
        y += 1.4 + len(rs) + gap
    ax.set_yticks(list(names)); ax.set_yticklabels(names.values()); ax.tick_params(axis='y', length=0, pad=2); ax.spines['left'].set_visible(False)
    ticks = range(lo, 101, step); ax.set_xticks([0] + [at(v) for v in ticks]); ax.set_xticklabels([0, *ticks]); ax.text(0.55, h + 2.7, label, ha='center', va='center')
    ax.plot([0.045, 0.065], [h, h], color='white', linewidth=2, zorder=5, clip_on=False, solid_capstyle='butt')
    for d in (0.045, 0.065): ax.plot([d - 0.012, d + 0.012], [h + 0.4, h - 0.4], color=INK, linewidth=0.5, zorder=6, clip_on=False)
    if top == 0 and x != 3.12: letter(ax, 'cd'[x > 5], x=-0.42, y=1 + 0.6 / h); ax.text(0, -1, 'human reads, haplotypes of the samples in the panel' if x < 5 else 'not in the panel', va='bottom')
def leg(x, title, cls):  # classes in the order of the bars
    fig.text(x / W, 0.25 / H4, title); fig.legend(handles=[Patch(color=c, label=l) for _, c, l in cls], loc='lower left', bbox_to_anchor=(x / W, 0.04 / H4), ncol=4, frameon=False, handlelength=0.8, columnspacing=1, handletextpad=0.4, borderaxespad=0, borderpad=0)
leg(0.1, 'quality value (QV) of the called haplotype', QV)
leg(3.75, 'QV ratio: QV of the called pair over QV of the best pair', QVR)
save(fig, 'fig4-genotype', 0.25)  # no figure title

# Fig. 5: the 48 haplotypes of sub48, a haplotypes with a homolog along three references, by species, one chromosome enlarged, distribution of samples;
# b PHRs per chromosome end; c the chromosomes of each window of one end; d introgression control
sp5 = dict(tsv(f'{FIG5_DATA}/sub48.species.tsv', header=False)); len5 = {r[0]: int(r[1]) for r in tsv(f'{FIG5_DATA}/sub48.fa.fai', header=False)}
n5, ns5 = len(sp5), len({h.split('#')[0] for h in sp5})
SPC = [s for s in SPECIES_COLOR if s in sp5.values()]
nsp = {s: sum(v == s for v in sp5.values()) for s in SPC}
if sum(nsp.values()) != n5: sys.exit(f'Fig. 5: {n5} haplotypes, species without a colour in {set(sp5.values()) - set(SPC)}')
# a: haplotypes with a homolog along each chromosome (impg depth -b, direct alignments, 1 kb bins); centromeres: SGD on S288C, impg query -x projections on the others
H5 = 9.3  # fits one page with the caption, prints at scale 0.898 (7.3 pt notes = 6.6 pt)
MEAN_RED = '#d62728'
sdep = collections.defaultdict(list)
for R in FIG5_REFS:
    for r in tsv(f"{FIG5_DATA}/species_depth.{R.replace('#', '-')}.1kb.tsv"): sdep[r['chrom']].append((int(r['start']), int(r['end']), [float(r[s]) for s in SPC]))
cen = {r[0]: (int(r[1]), int(r[2]), r[3]) for r in tsv(f'{FIG5_DATA}/sub48.cen.bed', header=False)}
proj = collections.defaultdict(list)  # projected centromeres, kept on the same-named chromosome
for r in tsv(f'{FIG5_DATA}/cen.projected.bedpe', header=False):
    if hap(r[0]) in FIG5_REFS[1:] and r[0].split('#')[-1] == 'chr' + ROMAN[int(r[6][3:])]: proj[r[0]].append((int(r[1]), int(r[2]), r[6]))
for c, v in proj.items():
    a, b = min(x[0] for x in v), max(x[1] for x in v)
    if b - a > 1000 or len({x[2] for x in v}) != 1: sys.exit(f'Fig. 5a: projected centromere hits on {c} span {a}-{b} ({sorted(set(x[2] for x in v))}): not one place')
    cen[c] = (a, b, v[0][2])
def stack(ax, c, wide=1):  # one chromosome: haplotypes by species, mean, centromere; an image with one column per bin (outlines leave hairlines in the top colour at every dip)
    b, up = sdep[c], 10  # up: image rows per haplotype
    img = np.full((n5 * up, len(b), 3), 255, dtype=np.uint8)
    for j, r in enumerate(b):
        low = 0
        for s, v in zip(SPC, r[2]): img[round(low * up):round((low + v) * up), j] = [round(255 * x) for x in to_rgb(SPECIES_COLOR[s])]; low += v
    ax.imshow(np.repeat(img, wide, axis=1), origin='lower', aspect='auto', interpolation='none', extent=(0, len(b) * (b[0][1] - b[0][0]) / 1e6, 0, n5))
    L = sum(r[1] - r[0] for r in b)
    mean = sum(sum(r[2]) * (r[1] - r[0]) for r in b) / L
    ax.axhline(mean, color=MEAN_RED, linestyle=(0, (3, 2)), linewidth=0.7, zorder=4)
    if c in cen: ax.axvline((cen[c][0] + cen[c][1]) / 2e6, color=INK, linewidth=0.8, zorder=3)
    ax.set_ylim(0, n5); ax.set_xlim(0, len5[c] / 1e6)
    return mean, [sum(r[2][i] * (r[1] - r[0]) for r in b) / L for i in range(len(SPC))]
fig = plt.figure(figsize=(W, H5))
X0, CW, CG, RH, RP, RT = 0.7, 1.8, 0.33, 0.145, 0.18, 1.05
names = [f'chr{ROMAN[k]}' for k in range(1, 17)]
refch = {R: [f'{R}#{n}' for n in names] for R in FIG5_REFS}
for R, cs in refch.items():
    for c in cs:
        if c not in sdep or [0] + [r[1] for r in sdep[c]] != [r[0] for r in sdep[c]] + [len5.get(c)]: sys.exit(f'Fig. 5a: the bins of {c} do not cover it from 0 to {len5.get(c)}')
mx = max(len5[c] for cs in refch.values() for c in cs)
fig.text(0.005, 1 - 0.65 / H5, 'a', fontsize=FL, weight='bold', va='bottom')
fig.text(0.03, 1 - 0.65 / H5, f'Haplotypes with a homolog along three references, by species (1 kb bins, y 0 to {n5}, red: mean)', fontsize=FS, va='bottom')
allm = {}
for j, R in enumerate(FIG5_REFS):
    x0 = X0 + j * (CW + CG)
    ncen = sum(c in cen for c in refch[R])
    fig.text(x0 / W, 1 - (RT - 0.1) / H5, f"{R.split('#')[0]} ({short(sp5[R])})\ncentromeres: {ncen} of 16 ({'SGD' if R == REF else 'projected'})", fontsize=FS, va='bottom')
    ax = axin(x0, RT, CW, 16 * RP + 0.02); ax.set_xlim(0, mx / 1e6); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.xaxis.set_major_locator(plt.MultipleLocator(0.5)); ax.grid(axis='x', color='#dddddd', linewidth=0.5); ax.set_xlabel('position (Mb)', labelpad=1)
    for k, c in enumerate(refch[R]):
        ax = axin(x0, RT + k * RP, CW * len5[c] / mx, RH); ax.set_xticks([])
        mean, per = stack(ax, c); allm[c] = (mean, per)
        ax.set_yticks([mean]); ax.set_yticklabels([f'{mean:.1f}'], color=MEAN_RED); ax.tick_params(axis='y', length=1.5, pad=1, colors=MEAN_RED)
        ax.spines['left'].set_color(GREY)
        if j == 0: fig.text(0.03 / W, 1 - (RT + k * RP + RH / 2) / H5, names[k], ha='left', va='center', fontsize=FS)
        log(f"Fig. 5a {c}: {len5[c]} bp, {len(sdep[c])} bins, mean haplotypes {mean:.3f} = " + ' + '.join(f'{short(s)} {v:.3f}' for s, v in zip(SPC, per)) +
            (f", {cen[c][2]} {cen[c][0]}-{cen[c][1]}" if c in cen else ', no centromere placed'))
    L = sum(len5[c] for c in refch[R])
    gm = [sum(allm[c][1][i] * len5[c] for c in refch[R]) / L for i in range(len(SPC))]
    log(f'Fig. 5a {R}: {L} bp, mean of all chromosomes {sum(gm):.3f} haplotypes = ' + ', '.join(f'{short(s)} {v:.3f} of {nsp[s]}' for s, v in zip(SPC, gm)) +
        f'; centromeres {ncen} of 16, missing {[c.split("#")[-1] for c in refch[R] if c not in cen]}')
fig.legend(handles=[Patch(color=SPECIES_COLOR[s], label=f"{short(s)} ({nsp[s]} haplotype{'s' * (nsp[s] > 1)})") for s in SPC] +
           [Line2D([], [], color=MEAN_RED, linestyle=(0, (3, 2)), linewidth=0.8, label='mean'), Line2D([], [], color=INK, linewidth=0.8, label='centromere')],
           loc='upper left', bbox_to_anchor=(X0 / W - 0.01, 1 - (RT + 15 * RP + RH + 0.32) / H5), ncol=3, frameon=False, fontsize=FN, handlelength=1)
TOP2, HB = 5.23, 2.34  # inches: top and height of b and c
def runs(windows):  # neighbour windows with the same value as one [start, end, value]: many viewers show a white seam between two rectangles
    out = []
    for a, b, v in windows:
        if out and out[-1][1:] == [a, v]: out[-1][1] = b
        else: out.append([a, b, v])
    return out
zc = f'{REF}#{ZOOM_CHROM}'
ax = axin(0.45, TOP2 - 0.33, 1.6, 1.33)
mean, per = stack(ax, zc, 8)
ax.set_yticks([0, 12, 24, 36, 48]); ax.xaxis.set_major_locator(plt.MultipleLocator(0.1))
ax.set_xlabel(f'{REF.split("#")[0]} {ZOOM_CHROM} (Mb)', labelpad=1); ax.set_ylabel('haplotypes', labelpad=4)
ax.set_title(f'{ZOOM_CHROM} enlarged: mean {mean:.1f}', loc='left', fontsize=FN)
tc5, ty0, ty1 = [(r[0], int(r[1]), int(r[2])) for r in tsv(f'{FIG5_DATA}/ty2.bed', header=False)][0]
inty = [r[2] for r in sdep[zc] if ty0 <= r[0] and r[1] <= ty1]
if tc5 != zc or not inty or any(v != [2, 0, 0, 0] for v in inty): sys.exit(f'Fig. 5a: the Ty2 element {tc5}:{ty0}-{ty1} has bins with other than 2 S. cerevisiae haplotypes: {inty}')
ax.text(ty0 / 1e6 - 0.004, n5 / 2, 'Ty2', ha='right', va='center', color='white', fontsize=FN)
log(f'Fig. 5a zoom {zc}: mean {mean:.3f}; ' + ', '.join(f'{short(s)} {v:.3f}' for s, v in zip(SPC, per)) + f'; Ty2 element {ty0}-{ty1}, {len(inty)} bins inside, 2 haplotypes in each')
# a: strains with a homolog at every base of all sequences (impg depth -b), in the classes of the text
rows5 = tsv(f'{FIG5_RES}/depth.tsv'); dist = {int(r['depth']): int(r['bp']) for r in rows5}
tot = sum(dist.values())
CLS = [(ns5, ns5), (24, ns5 - 1), (5, 23), (1, 4)]
cbp = {c: sum(v for k, v in dist.items() if c[0] <= k <= c[1]) for c in CLS}
if set(dist) != set(range(1, ns5 + 1)) or sum(cbp.values()) != tot or {(int(r['samples']), int(r['total_bp'])) for r in rows5} != {(ns5, tot)} or tot != sum(len5.values()): sys.exit(f'Fig. 5a: classes {cbp}, sum {tot}, sequences {sum(len5.values())} bp, strains {sorted(dist)}')
ax = axin(0.72, TOP2 + 1.7, 1.33, 0.66)
ax.barh(range(4), [v / 1e6 for v in cbp.values()], color='#9aa5b1', height=0.75)
for k, v in enumerate(cbp.values()): ax.text(v / 1e6 + 8, k, f'{100 * v / tot:.0f}%', va='center', fontsize=FN, color=GREY)
ax.set_yticks(range(4)); ax.set_yticklabels([f'all {a}' if a == b else f'{a} to {b}' for a, b in CLS]); ax.invert_yaxis(); ax.set_xlabel('Mb', labelpad=1)
ax.set_xlim(0, max(cbp.values()) / 1e6 * 1.3)
ax.set_title(f'all sequences, {tot / 1e6:.1f} Mb:\nstrains with a homolog', loc='left', fontsize=FN)
log(f'Fig. 5a distribution: {tot} bp, bp per class of strains {cbp}, percent {[round(100 * v / tot, 2) for v in cbp.values()]}')
# b: PHRs per chromosome end
ends = tsv(f'{FIG5_RES}/phr.tsv'); phr = [r for r in ends if r['region_start'] != '.']
y8 = tsv(f'{FIG5_RES}/sub48.y8.phr.tsv')[0]; hp = {hap(r['seq']) for r in phr}
if [len(ends), len(phr), len(hp), n5] != [int(y8[k]) for k in ('ends', 'ends_with_phr', 'haplotypes_with_phr', 'haplotypes')]: sys.exit(f'Fig. 5b: phr.tsv has {len(ends)} ends, {len(phr)} PHRs, {len(hp)} haplotypes, sub48.y8.phr.tsv {y8}')
nend = collections.Counter((r['self_chr'], r['arm']) for r in phr)
for r in tsv(f'{FIG5_RES}/sub48.y8.arms.tsv'):
    if int(r['ends_with_phr']) != nend[(r['chrom'], r['arm'])]: sys.exit(f"Fig. 5b: {r['chrom']} {r['arm']} has {nend[(r['chrom'], r['arm'])]} PHRs in phr.tsv, {r['ends_with_phr']} in sub48.y8.arms.tsv")
for (c, arm), v in list(nend.items()):  # sequences that join two chromosomes: one row
    if re.fullmatch('_'.join(['chr[IVX]+'] * 2), c): nend[('translocated', arm)] += v
rows5b = names + ['translocated']
if sum(nend[(c, a)] for c in rows5b for a in ('parm', 'qarm')) != len(phr) or {sp5[h] for h in hp} != {'Saccharomyces cerevisiae'}: sys.exit('Fig. 5b: a PHR on another sequence, or outside S. cerevisiae')
if nend[('translocated', 'parm')]: sys.exit('Fig. 5b: a left end with a PHR on a translocated sequence, its bar would hide the row name')
WB, NW = 1.92, 0.25  # inches: width of b, half width of the column of names
lm, rm = (max(nend[(c, a)] for c in rows5b) for a in ('parm', 'qarm')); u = (WB - 2 * NW - 0.34) / (lm + rm); xc = 0.17 + lm * u + NW
ax = axin(2.27, TOP2, WB, HB); ax.set_xlim(0, WB); ax.set_ylim(len(rows5b) - 0.4, -0.6); ax.axis('off')
for k, c in enumerate(rows5b):
    if c in names: ax.text(xc, k, c, ha='center', va='center', fontsize=FN)
    else: ax.text(xc + NW - 0.03, k, c, ha='right', va='center', fontsize=FN)
    for arm, sg, ha in (('parm', -1, 'right'), ('qarm', 1, 'left')):
        v = nend[(c, arm)]
        if v: ax.barh(k, sg * v * u, left=xc + sg * NW, height=0.7, color=SPECIES_COLOR['Saccharomyces cerevisiae'], linewidth=0); ax.text(xc + sg * (NW + v * u + 0.025), k, v, ha=ha, va='center', fontsize=FN, color=GREY)
ax.text(xc - NW, -0.95, 'left end', ha='right', fontsize=FN); ax.text(xc + NW, -0.95, 'right end', ha='left', fontsize=FN); ax.text(xc, len(rows5b) + 0.9, 'sequence ends with a PHR', ha='center')
for x, l, s in ((2.2, 'b', f'Pseudo-homolog regions (PHRs)\nat {len(phr)} of {len(ends):,} sequence ends'), (4.22, 'c', f'left end of {ZOOM_CHROM}, {nend[(ZOOM_CHROM, "parm")]} haplotypes with a PHR:\nchromosomes homologous to each 5 kb window')):
    fig.text(x / W, 1 - (TOP2 - 0.52) / H5, l, fontsize=FL, weight='bold'); fig.text((x + 0.17) / W, 1 - (TOP2 - 0.61) / H5, s, va='top', linespacing=1.15)
log(f'Fig. 5b: {len(phr)} of {len(ends)} ends, {len(hp)} of {n5} haplotypes; left ' + ' '.join(f"{c}:{nend[(c, 'parm')]}" for c in rows5b) + '; right ' + ' '.join(f"{c}:{nend[(c, 'qarm')]}" for c in rows5b))
# c: the chromosomes that each 5 kb window of one left end is homologous to (at least 5 intervals), haplotypes with a PHR there
win = collections.defaultdict(list)
for r in tsv(f'{FIG5_DATA}/left60.{ZOOM_CHROM}.windows.tsv'): win[r['seq']].append((int(r['window_start']) / 1e3, int(r['window_end']) / 1e3, [c for c in r['chrs_involved'].split(',') if c != '.'], r['passes_threshold']))
call = {r['seq']: (int(r['region_end']) / 1e3, set(r['chrs_involved'].split(','))) for r in phr if (r['self_chr'], r['arm'], r['region_start']) == (ZOOM_CHROM, 'parm', '0')}
for s, (e, cs) in call.items():
    w = [x for x in win[s] if x[1] <= e]
    if w[-1][1] != e or w[-1][3] != 'True' or {c for x in w for c in x[2]} != cs or any((len(x[2]) > 1) != (x[3] == 'True') for x in win[s]): sys.exit(f'Fig. 5c: the windows of {s} give {w}, phr.tsv 0-{e} kb with {cs}')
part = collections.Counter(c for _, cs in call.values() for c in cs if c != ZOOM_CHROM)
arm = next(r for r in tsv(f'{FIG5_RES}/sub48.y8.arms.tsv') if (r['chrom'], r['arm']) == (ZOOM_CHROM, 'parm'))
if len(call) != int(arm['ends_with_phr']) or dict(part) != {k: int(v) for k, v in (x.split(':') for x in arm['partner_chromosomes'].split(','))}: sys.exit(f'Fig. 5c: {len(call)} calls with {part}, sub48.y8.arms.tsv {arm}')
two = [c for c, _ in part.most_common(2)]; rest = sorted((c for c in part if c not in two), key=names.index)
pcol = {**{c: SERIES[5] for c in rest}, two[0]: SERIES[6], two[1]: SERIES[4], ZOOM_CHROM: '#d0d0d0'}
rows5 = sorted(call, key=lambda s: ([two[0] in call[s][1], two[1] in call[s][1]].index(True), -call[s][0], s))
ax = axin(5.05, TOP2, 1.86, HB)
for k, s in enumerate(rows5):
    for a, b, cs in runs((a, b, sorted(cs, key=lambda c: (c == ZOOM_CHROM, names.index(c)))) for a, b, cs, _ in win[s]):
        for i, c in enumerate(cs): ax.add_patch(Rectangle((a, k - 0.4 + 0.66 * i / len(cs)), b - a, 0.66 / len(cs), color=pcol[c], linewidth=0))
    ax.plot([0, call[s][0]], [k + 0.36] * 2, color=INK, linewidth=1, solid_capstyle='butt')
ax.set_yticks(range(len(rows5))); ax.set_yticklabels([hap(s) for s in rows5]); ax.set_ylim(len(rows5) - 0.4, -0.6); ax.set_xlim(0, 60); ax.tick_params(axis='y', length=0)
ax.set_xlabel('distance from the left end (kb)', labelpad=1)
fig.legend(handles=[Patch(color=pcol[c], label=c) for c in two] + [Patch(color=SERIES[5], label='chr' + ', '.join(c[3:] for c in rest)), Patch(color=pcol[ZOOM_CHROM], label=ZOOM_CHROM), Line2D([], [], color=INK, linewidth=1, label='PHR')],
           loc='upper left', bbox_to_anchor=(4.39 / W, 1 - (TOP2 - 0.33) / H5), ncol=3, frameon=False, fontsize=FN, handlelength=1, columnspacing=1, borderpad=0, borderaxespad=0, labelspacing=0.2)
for s in rows5: log(f"Fig. 5c {s}: PHR 0-{call[s][0]:.0f} kb, windows " + ' '.join('+'.join(c[3:] for c in x[2]) or '.' for x in win[s]))
log(f'Fig. 5c: {len(call)} haplotypes, partner chromosomes {dict(part)}')
# d: introgression positive control, species of the best homolog per 1 kb window
pc = {r['contig']: r for r in tsv(f'{FIG5_RES}/introgression/positive_control.tsv') if r['aligner'] == FIG5_INPUT}
ctl = [c for c, _ in INTROGRESSION]
segs = [r for q in sorted({hap(c).replace('#', '-') for c in ctl}) for r in tsv(f'{FIG5_RES}/introgression/segments.{FIG5_INPUT}.{q}.tsv') if r['kept'] == 'yes']
extra = sum(int(r['length']) for r in segs if r['query'] not in ctl)
TOPD = 8.52
gap, ww = 0.25, [max((lim or len5[c]) / 1e6, 0.3) for c, lim in INTROGRESSION]
drawn = set()
sc = (W - 0.45 - 0.14 - gap * (len(ww) - 1)) / sum(ww); x0 = 0.45
for (c, lim), w in zip(INTROGRESSION, ww):
    L = lim or len5[c]; ax = axin(x0, TOPD, w * sc, 0.2); x0 += w * sc + gap
    bp = collections.Counter()
    for a_, b_, sp in runs((int(r[1]), int(r[2]), sp5[hap(r[3])]) for r in tsv(f"{FIG5_DATA}/best.{hap(c).replace('#', '-')}.{c.split('#')[-1]}.tsv", header=False) if int(r[1]) < L):
        bp[short(sp)] += b_ - a_; drawn.add(short(sp))
        ax.add_patch(Rectangle((a_ / 1e3, 0), (b_ - a_) / 1e3, 1, color=SPECIES_COLOR[sp], linewidth=0))
    ax.add_patch(Rectangle((0, 0), L / 1e3, 1, facecolor='none', edgecolor='#bbbbbb', linewidth=0.4))
    r = pc[c]; seg = sum(int(q['length']) for q in segs if q['query'] == c)
    if seg != int(r['called_Sk_bp']) or int(r['length']) != len5[c] or int(r['called_outside_expected_bp']) != 0: sys.exit(f'Fig. 5d {c}: segments give {seg} bp, positive_control.tsv {r}')
    ax.text(0, 1.15, f"{int(r['called_in_expected_bp']):,} of {int(r['expected_bp']):,} bp", fontsize=FN, va='bottom')
    ax.plot([int(r['expected_start']) / 1e3, min(int(r['expected_end']), L) / 1e3], [-0.3] * 2, color=INK, linewidth=1.2, solid_capstyle='butt')
    ax.set_xlim(0, L / 1e3); ax.set_ylim(-0.6, 1); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xlabel(f'{c}, ' + (f'0-{L / 1e3:.0f} kb' if lim else 'kb'), labelpad=1)
    log(f"Fig. 5d {c}: expected [{r['expected_start']}, {r['expected_end']}) {r['expected_bp']} bp, called S. kudriavzevii inside {r['called_in_expected_bp']}, outside {r['called_outside_expected_bp']}; "
        f'best-homolog bp by species in the first {L} bp {dict(bp)}')
log(f'Fig. 5d: {extra} bp called on the other contigs of the {len(ctl)} control contigs\' haplotypes')
fig.text(0.005, 1 - 7.99 / H5, 'd', fontsize=FL, weight='bold', va='top')
fig.text(0.03, 1 - 8.0 / H5, f'Introgression: species of the best homolog of each 1 kb window of three contigs\nblack line: known S. kudriavzevii segment, number: bp called in it ({extra:,} bp called on the other {ctl[0].split("#")[0]} contigs)', va='top')
fig.legend(handles=[Patch(color=SPECIES_COLOR[s], label=short(s)) for s in SPC if short(s) in drawn], loc='lower center', bbox_to_anchor=(0.5, 0), ncol=4, frameon=False, fontsize=FN)
save(fig, 'fig5-yeast', 0.45)  # no figure title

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
gsa = fig.add_gridspec(1, 2, left=0.28, right=0.975, top=0.9, bottom=0.55, wspace=0.1)
gs = fig.add_gridspec(1, 5, width_ratios=[1.7, 0.6, 1.5, 0.45, 1.45], left=0.17, right=0.985, top=0.37, bottom=0.17, wspace=0)  # b, spacer, c, spacer, d
ax1, ax2 = fig.add_subplot(gsa[0, 0]), fig.add_subplot(gsa[0, 1])
for ax, k, lab in ((ax1, 1, 'wall time (s)'), (ax2, 2, 'peak memory (GB)')):
    ax.barh(range(len(costs)), [c[k] for c in costs], color=SERIES[0], height=0.65)
    ax.set_xscale('log'); ax.invert_yaxis(); ax.set_xlabel(lab)
    for j, c in enumerate(costs):
        ax.text(c[k] * 1.3, j, f'{c[k]:.3g}', va='center', fontsize=FN, color=GREY)
    ax.set_xlim(min(c[k] for c in costs) / 2, max(c[k] for c in costs) * 8)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}')); ax.xaxis.set_minor_formatter(NullFormatter())  # 0.01, not 10^-2
ax1.set_yticks(range(len(costs))); ax1.set_yticklabels([c[0] for c in costs]); ax2.set_yticks([])
ax1.set_title('cost of each step', loc='left')
letter(ax1, 'a', x=-0.6)
ax = fig.add_subplot(gs[0, 0])
gc = {'impg': [r for r in tsv('graph/chrV/gfa.check.tsv') if r['graph'].endswith('/impg.gfa')], 'pggb': [r for r in tsv('graph/chrV/gfa.check.tsv') if '/pggb/' in r['graph']]}
for k, v in gc.items():
    if len(v) != 1 or v[0]['paths_equal'] != v[0]['fasta_sequences']: sys.exit(f'S1b: {k} gfa check rows {v}: expected one row with every path equal to its input')
gc = {k: v[0] for k, v in gc.items()}
log(f"S1b: PGGB {gc['pggb']['graph']}")
meas = [('wall time (s)', STEPS['graph.chrV.impg.graph']['wall'], STEPS['graph.chrV.pggb']['wall'], '{:.0f}'),
        ('peak memory (GB)', STEPS['graph.chrV.impg.graph']['rss_gb'], STEPS['graph.chrV.pggb']['rss_gb'], '{:.2f}'),
        ('graph bp (Mb)', int(gc['impg']['segment_bp']) / 1e6, int(gc['pggb']['segment_bp']) / 1e6, '{:.2f}'),
        ('nodes (k)', int(gc['impg']['segments']) / 1e3, int(gc['pggb']['segments']) / 1e3, '{:.0f}')]
for j, (l, a_, b_, f) in enumerate(meas):
    ax.barh(j, a_ / b_, color=SERIES[0], height=0.6)
    ax.text(max(a_ / b_, 1) + 0.04, j, f'{f.format(a_)} / {f.format(b_)}', va='center', fontsize=FN, color=GREY)
    log(f'S1b {l}: impg {a_} PGGB {b_}')
ax.axvline(1, color=GREY, linewidth=0.5, linestyle=(0, (2, 2)))
ax.set_yticks(range(len(meas))); ax.set_yticklabels([m[0] for m in meas]); ax.invert_yaxis(); ax.set_xlim(0, 2.1)
ax.set_xlabel('impg graph / PGGB')
nctg = gc['impg']['fasta_sequences']
ax.set_title(f'chrV, {nctg} contigs:\nimpg vs {PGGB_LABEL}', loc='left')
letter(ax, 'b', x=-0.5)
ax = fig.add_subplot(gs[0, 2])
rec = tsv('region/recall.tsv')
lines = [('wfmash.giant_0.99.paf', 'sparse, 2 nearest / all pairs (wfmash)'), ('wfmash.tree_5_2_0.05.paf', 'sparse, 5 nearest / all pairs (wfmash)'),
         ('wfmash.none.paf', 'wfmash / FastGA, all pairs'), ('syng', f'SYNG / FastGA ({NCER} S. cerevisiae)')]
for k, (lab_, txt) in enumerate(lines):
    pts = sorted((int(r['max_depth']), float(r['recall'])) for r in rec if r['input'] == lab_)
    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=SERIES[k], marker='o', markersize=3, linewidth=1.2, label=txt)
    log(f'S1c {lab_}: recall by -m ' + ', '.join(f'{m}:{v}' for m, v in pts))
ax.set_xticks([1, 2, 3]); ax.set_xlabel('transitive depth (hops)'); ax.set_ylabel('bp recall'); ax.set_ylim(0, 1.05)
ax.legend(loc='upper left', bbox_to_anchor=(-0.55, -0.36), ncol=2, frameon=False, fontsize=FN, handlelength=1.2, columnspacing=1)
ax.set_title('recall of 100 kb tiles', loc='left')
letter(ax, 'c', x=-0.2)
ax = fig.add_subplot(gs[0, 4]); letter(ax, 'd', x=-0.03)
placeholder(ax, 'query time vs region size', 'Not in this run: the HPRC comparison (impg vs Shredtools vs vg chunk) is a separate human experiment.')
save(fig, 'figS1-cost', 0.3)  # no figure title
log('done')
