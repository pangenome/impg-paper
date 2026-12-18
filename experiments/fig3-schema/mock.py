# Fig. 3a: inputs -> partition -> graph per region -> lace, and gfa2vcf per region -> lace.
# Inputs shown once in Fig. 1, so no input box here (user, 2026-12-18). File icons from experiments/figures/file_icons.py.
# Writes partition_lace_gfa2vcf.svg, and .pdf and .png through Inkscape. Smallest font S = 18 px, printed size logged by plot_figures.py (1100 px = 6.94 in).
import os, subprocess, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures"))
from file_icons import icon
CHR1, CHR2 = "#c8491a", "#00b894"; C = [CHR1, CHR1, CHR2];  # colour by chromosome (user, 2026-12-18): regions 1-2 on chr 1, region 3 on chr 2
INK = "#161b22"; ORANGE = "#a83d12"; GREY = "#c9d0d9"; SLATE = "#4a5563"
S, SM, SH, MONO = 18, 19, 20, 18  # text, ellipsis, headings, monospaced commands (px)
o = []
def t(x, y, s, size=16, fill=INK, anchor="start", bold=False, mono=False):
    f = "DejaVu Sans Mono, monospace" if mono else "Liberation Sans, Arial, sans-serif"
    o.append(f'<text x="{x}" y="{y}" font-family="{f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{700 if bold else 400}">{s}</text>')
def r(x, y, w, h, fill, stroke="none", sw=1, rx=2):
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def line(x1, y1, x2, y2, c=SLATE, w=2, dash=None, arrow=False):
    d = f' stroke-dasharray="{dash}"' if dash else ""; m = ' marker-end="url(#a)"' if arrow else ""
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"{d}{m}/>')
def node(x, y, w, i): r(x, y - 7, w, 14, C[i], SLATE, 0.8)
# Region graphs, in a 100-unit box: nodes (x, dy, width, height), edges (from, to). Region 1: one SNP bubble. Region 2: a deletion
# (an edge that skips a node) and a SNP. Region 3: a structural variant (a long branch, split around a nested SNP bubble).
GRAPHS = [([(0, 0, 30, 14), (40, -16, 10, 14), (40, 16, 10, 14), (60, 0, 40, 14)], [(0, 1), (0, 2), (1, 3), (2, 3)]),
          ([(0, 0, 14, 14), (24, -16, 14, 14), (48, 0, 12, 14), (68, -16, 8, 14), (68, 16, 8, 14), (86, 0, 14, 14)],
           [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 5), (4, 5)]),
          ([(0, 0, 12, 14), (20, 16, 14, 14), (40, 9, 8, 8), (40, 23, 8, 8), (54, 16, 14, 14), (78, 0, 22, 14)],
           [(0, 5), (0, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, 5)])]
ALT = [{2}, {4}, {3}]  # alt SNP node of each region graph, drawn as in the rows
NVAR = [1, 2, 2]  # VCF records per region graph: the SNP; the deletion and the SNP; the structural variant and the SNP nested in it
def graph(x, y, i, sc=1.0):  # region graph i at x (left), y (centre), scaled by sc
    nodes, edges = GRAPHS[i]
    P = [(x + nx * sc, y + dy * sc, w * sc, h * sc) for nx, dy, w, h in nodes]
    for a, b in edges:
        line(P[a][0] + P[a][2], P[a][1], P[b][0], P[b][1], SLATE, 1.6 if sc == 1 else 1.3)
    for k, (nx, ny, w, h) in enumerate(P): r(nx, ny - h / 2, w, h, "#2b3440" if k in ALT[i] else C[i], SLATE, 0.8)

DX, DY, RX = 10, -14, 80  # body shift; RX moves the laced outputs right into the width the input box left
W, H = 1100, 386  # H/W as before (418/1190), so Fig. 3a keeps its 2.44 in height and everything prints 8% larger
CX = [285, 425, 567]  # region column centres; region 3 holds the chr 2 homologs, "..." the other regions
for x, s in zip(CX, ["region 1", "region 2", "region 3"]): t(x, 40, s, SH, anchor="middle", bold=True)
t(655, 40, "…", 20, SLATE, "middle"); t(890 + RX, 40, "all sequences", SH, anchor="middle", bold=True)
# row 1: all sequences, cut into regions of homologs, not into chromosomes (impg 32933b8 src/commands/partition.rs:314-463).
# A1-D1 are chromosome 1, A2-C2 chromosome 2 of haplotypes A-D. B1 and D1 carry a translocated piece of chromosome 2 after a breakpoint:
# that piece joins region 3 with A2-C2, and the region border on B1 and D1 falls at the breakpoint, as for CIH#1 chrVIII_chrXII in yeast12.
for k, (c, lab) in enumerate(((CHR1, "chr 1"), (CHR2, "chr 2"))): r(20 + k * 84, 30, 16, 10, c, rx=1); t(42 + k * 84, 40, lab, S, SLATE)
t(20, 90, "impg partition", MONO, ORANGE, mono=True); t(20, 112, "cut all sequences", S); t(20, 130, "into regions", S)
# Rows drawn like an alignment of each region (graphically only), with the variants of the region graphs below:
# region 1 SNP: alt (dark cell) in B1, D1, so B1 and D1 take the dark node of the bubble; region 2 deletion: A1, C1 skip the
# top node (gap), and SNP alt in C1 only; region 3 structural variant: B1, A2 and C2 take the long branch, D1 and B2 the edge that
# skips it (gap where the others have the long block); the SNP nested in the long branch has its alt in C2 only.
VAR = "#2b3440"  # alt allele, in rows and graph nodes
def seg(x0, x1, y, i): r(x0, y, x1 - x0, 10, C[i], rx=1)
def gap(x0, x1, y): line(x0 + 2, y + 5, x1 - 2, y + 5, SLATE, 1.4, "3 2")
def snp(x, y): r(x, y - 1, 7, 12, VAR, rx=1)
YR = dict(zip(["A1", "B1", "C1", "D1", "A2", "B2", "C2"], [52, 68, 84, 100, 120, 136, 152]))
for n in ("A1", "B1", "C1", "D1"):
    y = YR[n]; seg(215, 355, y, 0)
    if n in ("B1", "D1"): snp(270, y)
    if n in ("A1", "C1"): seg(357, 380, y, 1); gap(380, 412, y); seg(412, 493, y, 1)
    else: seg(357, 493, y, 1)
    if n == "C1": snp(450, y)
for n in ("B1", "D1", "A2", "B2", "C2"):
    y = YR[n]; seg(495, 512, y, 2); seg(600, 640, y, 2)
    if n in ("B1", "A2", "C2"): seg(512, 600, y, 2)
    else: seg(512, 538, y, 2); gap(538, 600, y)
    if n == "C2": snp(560, y)
for n, y in YR.items():
    t(208, y + 9, n, S, SLATE, "end", True)
    if n[1] == "2": t(655, y + 8, "…", SM, SLATE, "middle")
for n in ("B1", "D1"):  # the breakpoints, chromosome 1 then a piece of chromosome 2
    line(494, YR[n] - 4, 494, YR[n] + 14, INK, 3); t(648, YR[n] + 9, "translocation: chr 1 + chr 2", S, SLATE)
for x in (356, 494): line(x, 44, x, 166, INK, 1.4, "4 4")
# row 2: one graph per region
G2 = 222
for x in CX: line(x, 169, x, 188, SLATE, 2, None, True)
t(20, 217, "impg graph", MONO, ORANGE, mono=True); t(20, 239, "one graph", S); t(20, 257, "per region", S)
for i, x in enumerate(CX): graph(x - 50, G2, i)
t(655, G2 + 5, "…", 20, SLATE, "middle")
line(690, G2, 800 + RX, G2, SLATE, 2, None, True); t(745 + RX / 2, G2 - 10, "impg lace", S, ORANGE, "middle", mono=True)
for k in range(3):  # laced graph: the three region graphs in order, joined end to start
    graph(806 + RX + k * 64, G2, k, 0.6)
    if k: line(806 + RX + k * 64 - 4, G2, 806 + RX + k * 64, G2, INK, 3)
t(890 + RX, G2 + 44, "GFA", 18, SLATE, "middle", True)
# row 3: variants per region
for x in CX: line(x, 256, x, 274, SLATE, 2, None, True)
t(20, 314, "impg gfa2vcf", MONO, ORANGE, mono=True); t(20, 336, "variants of", S); t(20, 354, "each region", S)
for i, x in enumerate(CX): o.append(icon("VCF", x - 23, 280, stripes=[C[i]] * NVAR[i]))
t(655, 312, "…", 20, SLATE, "middle")
line(690, 308, 800 + RX, 308, SLATE, 2, None, True); t(745 + RX / 2, 298, "impg lace", S, ORANGE, "middle", mono=True)
o.append(icon("VCF", 867 + RX, 280, stripes=[C[i] for i in range(3) for _ in range(NVAR[i])]))
r(215, 368, 465, 1.5, SLATE); t(447, 392, "each region on its own, in parallel", S, SLATE, "middle")
body, o = o, []
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
       f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{SLATE}"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(o) + f'<g transform="translate({DX},{DY})">' + "".join(body) + "</g></svg>")
open("partition_lace_gfa2vcf.svg", "w").write(svg)
print(f"[{time.strftime('%F %T %Z')}] wrote partition_lace_gfa2vcf.svg, {len(o) + len(body)} elements, {W}x{H} px", file=sys.stderr)
for ext, opt in (("pdf", []), ("png", ["--export-dpi=300"])):
    subprocess.run(["inkscape", "partition_lace_gfa2vcf.svg", f"--export-type={ext}", f"--export-filename=partition_lace_gfa2vcf.{ext}", "--export-text-to-path"] + opt, check=True)
    print(f"[{time.strftime('%F %T %Z')}] wrote partition_lace_gfa2vcf.{ext}", file=sys.stderr)
