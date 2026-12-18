# Fig. 3a: inputs -> partition -> graph per region -> lace, and gfa2vcf per region -> lace.
# Writes partition_lace_gfa2vcf.svg, and .pdf and .png through Inkscape. Smallest font S = 18 px: 7.3 pt in print (1190 px = 6.94 in, x 0.96).
import subprocess, sys, time
C = ["#c8491a", "#e08a68", "#f2c4b2"]; INK = "#161b22"; ORANGE = "#a83d12"; GREY = "#c9d0d9"; SLATE = "#4a5563"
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
def graph(x, y, i):  # one bubble, 100 units wide
    for a, b, c, d in [(x+16, y, x+40, y-18), (x+60, y-18, x+84, y), (x+16, y, x+43, y+18), (x+57, y+18, x+84, y)]: line(a, b, c, d, SLATE, 1.6)
    node(x, y, 16, i); node(x+40, y-18, 20, i); node(x+43, y+18, 14, i); node(x+84, y, 16, i)
def vcf(x, y, stripes):  # file icon 46x56
    o.append(f'<path d="M{x},{y} h32 l14,14 v42 h-46 z" fill="#ffffff" stroke="{SLATE}" stroke-width="1.6"/><path d="M{x+32},{y} v14 h14" fill="none" stroke="{SLATE}" stroke-width="1.6"/>')
    for k, i in enumerate(stripes): r(x+7, y+(17+k*9 if len(stripes) > 1 else 19), 32, 6 if len(stripes) > 1 else 8, C[i], SLATE, 0.6)
    t(x+23, y+(51 if len(stripes) < 3 else 53), "VCF", 16, SLATE, "middle", True)  # 16 px fits the icon

DX = 190  # the input column on the left
W, H = 1000 + DX, 440
CX = [285, 425, 605]  # region column centres
for x, s in zip(CX, ["region 1", "region 2", "region N"]): t(x, 40, s, SH, anchor="middle", bold=True)
t(515, 40, "…", 20, SLATE, "middle"); t(890, 40, "all sequences", SH, anchor="middle", bold=True)
# row 1: all sequences, cut into regions
t(20, 90, "impg partition", MONO, ORANGE, mono=True); t(20, 112, "cut all sequences", S); t(20, 130, "into regions", S)
ends = [[215, 355, 357, 493, 537, 675], [225, 355, 357, 493, 537, 660], [215, 355, 357, 480, 537, 675], [240, 355, 357, 493, 550, 675]]
for k, e in enumerate(ends):
    y = 62 + k * 20
    for i in range(3): r(e[2*i], y, e[2*i+1] - e[2*i], 11, C[i])
    t(204, y + 10, "ABCD"[k], S, SLATE, "middle", True)
    t(515, y + 9, "…", SM, SLATE, "middle")
for x in (356, 536): line(x, 52, x, 142, INK, 1.4, "4 4")
# row 2: one graph per region
for x in CX: line(x, 146, x, 178, SLATE, 2, None, True)
t(20, 210, "impg graph", MONO, ORANGE, mono=True); t(20, 232, "one graph", S); t(20, 250, "per region", S)
for i, x in enumerate(CX): graph(x - 50, 215, i)
t(515, 220, "…", 20, SLATE, "middle")
line(678, 215, 800, 215, SLATE, 2, None, True); t(737, 205, "impg lace", S, ORANGE, "middle", mono=True)
for k, x in enumerate((808, 868, 928)):  # laced graph
    for a, b, c, d in [(x+9, 215, x+22, 200), (x+32, 200, x+45, 215), (x+9, 215, x+23, 230), (x+31, 230, x+45, 215)]: line(a, b, c, d, SLATE, 1.4)
    node(x, 215, 9, k); node(x+22, 200, 10, k); node(x+23, 230, 8, k); node(x+45, 215, 9, k)
for x in (862, 922): line(x, 215, x + 6, 215, INK, 3)
t(890, 262, "pangenome graph (GFA)", S, anchor="middle")
# row 3: variants per region
for x in CX: line(x, 244, x, 306, SLATE, 2, None, True)
t(20, 332, "impg gfa2vcf", MONO, ORANGE, mono=True); t(20, 354, "variants of", S); t(20, 372, "each region", S)
for i, x in enumerate(CX): vcf(x - 23, 314, [i])
t(515, 346, "…", 20, SLATE, "middle")
line(678, 342, 800, 342, SLATE, 2, None, True); t(737, 332, "impg lace", S, ORANGE, "middle", mono=True)
vcf(867, 308, [0, 1, 2]); t(890, 392, "variants (VCF)", S, anchor="middle")
r(215, 400, 460, 1.5, SLATE); t(445, 424, "each region on its own, in parallel", S, SLATE, "middle")
body, o = o, []
# inputs, as in Fig. 1: sequences plus alignments or the syncmer graph, into impg partition
r(8, 52, 168, 142, "#f6f7f9", SLATE, 1.2, 6)
t(92, 76, "Sequences", S, INK, "middle", True); t(92, 95, "FASTA, AGC", S, SLATE, "middle")
t(92, 118, "+ alignments", S, INK, "middle", True); t(92, 137, "PAF, 1ALN, TPA", S, SLATE, "middle")
t(92, 160, "or syncmer graph", S, INK, "middle", True); t(92, 179, "SYNG", S, SLATE, "middle")
line(178, 100, DX + 14, 100, SLATE, 2, None, True)
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
       f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{SLATE}"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(o) + f'<g transform="translate({DX},0)">' + "".join(body) + "</g></svg>")
open("partition_lace_gfa2vcf.svg", "w").write(svg)
print(f"[{time.strftime('%F %T %Z')}] wrote partition_lace_gfa2vcf.svg, {len(o) + len(body)} elements, {W}x{H} px", file=sys.stderr)
for ext, opt in (("pdf", []), ("png", ["--export-dpi=300"])):
    subprocess.run(["inkscape", "partition_lace_gfa2vcf.svg", f"--export-type={ext}", f"--export-filename=partition_lace_gfa2vcf.{ext}", "--export-text-to-path"] + opt, check=True)
    print(f"[{time.strftime('%F %T %Z')}] wrote partition_lace_gfa2vcf.{ext}", file=sys.stderr)
