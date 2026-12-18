# Fig. 2a: how impg query works, in two lanes that merge (impg ee1d316).
# Alignments: one interval tree per sequence (coitrees BasicCOITree, src/impg.rs:343, built per target at :2487 and :2619);
#   the region is looked up in the tree of its sequence and every overlapping alignment is a hit (Impg::query_each, src/impg.rs:2716).
# SYNG: the region's syncmers come from walking its path in the GBWT (walk_path_range_from_sampled_steps, src/syng.rs:5037-5056);
#   every occurrence of each syncmer on other paths is located (locate_node_occurrences_with_counts, src/syng.rs:4635, used at :5592)
#   and the occurrences, as anchors, are grouped per path and strand and merged into one hit interval (src/syng.rs:5640-5664).
# Shared: the region is projected through each hit (CIGAR for alignments, src/impg.rs:3529; chained anchors and end alignment
#   for SYNG, src/syng_transitive.rs:73, :351, :438), optionally queried again hop by hop, merged, and written as BED, FASTA or GFA.
# No option names in the figure (user, 2026-12-18). File icons from experiments/figures/file_icons.py.
# Writes query.svg, and .pdf and .png through Inkscape. Smallest font S = 18 px: 7.9 pt in print (1140 px = 6.94 in, x 0.96).
import os, subprocess, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures"))
from file_icons import icon
C = ["#c8491a", "#e08a68", "#f2c4b2"]; INK = "#161b22"; GREY = "#c9d0d9"; SLATE = "#4a5563"
S, SH = 18, 20  # text, headings (px)
o = []
def t(x, y, s, size=16, fill=INK, anchor="start", bold=False):
    o.append(f'<text x="{x}" y="{y}" font-family="Liberation Sans, Arial, sans-serif" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{700 if bold else 400}">{s}</text>')
def r(x, y, w, h, fill, stroke="none", sw=1, rx=2):
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def line(x1, y1, x2, y2, c=SLATE, w=2, dash=None, arrow=False):
    d = f' stroke-dasharray="{dash}"' if dash else ""; m = ' marker-end="url(#a)"' if arrow else ""
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"{d}{m}/>')
def circ(x, y, fill, stroke): o.append(f'<circle cx="{x}" cy="{y}" r="5.5" fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>')
def band(x1, x2, y1, u1, u2, y2, fill):  # projection: [x1, x2] at y1 onto [u1, u2] at y2
    o.append(f'<path d="M{x1},{y1} L{x2},{y1} L{u2},{y2} L{u1},{y2} z" fill="{fill}" fill-opacity="0.75" stroke="none"/>')
def seq(x, y, w, name, reg=None, col=0):  # a sequence bar with its name, and a region on it
    r(x, y, w, 8, GREY); t(x - 8, y + 9, name, S, SLATE, "end", True)
    if reg: r(reg[0], y - 3, reg[1] - reg[0], 14, C[col], SLATE, 0.8)

W, H = 1140, 302  # no input bar: both lanes start from the S288C region (user, 2026-12-18); 1.84 in tall in Fig. 2a, as before
DX = {"lanes": -168, "project": -132, "hop": -96, "out": -60}  # each section moved left, the freed width spread into the gaps
def group(name, k): o[k:] = [f'<g transform="translate({DX[name]},0)">'] + o[k:] + ["</g>"]
k0 = len(o)
# lane 1, alignments: the interval tree of S288C, nodes drawn at their coordinates; the two that overlap the region are hits on A and B
RA, RB = 356, 416  # region on S288C
t(178, 22, "1  alignments: interval tree", SH, INK, bold=True)
seq(256, 40, 250, "S288C", (RA, RB))
tree = {0: (330, 440, 0, "A"), 1: (262, 330, 1, ""), 2: (424, 470, 1, ""), 3: (258, 300, 2, ""), 4: (310, 350, 2, ""), 5: (400, 460, 2, "B"), 6: (470, 505, 2, "")}
YD = [74, 100, 126]
for p_, c_ in ((0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)):
    a, b = tree[p_], tree[c_]; line((a[0] + a[1]) / 2, YD[a[2]], (b[0] + b[1]) / 2, YD[b[2]], GREY, 1.4)
for x0, x1, d, lab in tree.values():
    line(x0, YD[d], x1, YD[d], C[0] if lab else GREY, 7)
    if lab: t(x1 + 7, YD[d] + 6, lab, S, SLATE, bold=True) if d == 0 else t((x0 + x1) / 2, YD[d] + 25, lab, S, SLATE, "middle", True)  # leaf label under its bar
line(RA, 32, RA, 140, INK, 1.2, "4 4"); line(RB, 32, RB, 140, INK, 1.2, "4 4")
# lane 2, SYNG: the region's syncmers on the S288C path, and their occurrences on the paths of A and B
t(178, 184, "1  SYNG: shared syncmers", SH, INK, bold=True)
YS, YA, YB = 206, 248, 290
occ = {YA: [328, 348, 368], YB: [292, 312, 332]}
for y, xs in occ.items():
    r(xs[0] - 11, y - 7, xs[-1] - xs[0] + 22, 14, C[2], rx=3)
    for xq, xt in zip([366, 386, 406], xs): line(xq, YS, xt, y, SLATE, 1.1)
for y, xs in occ.items():  # SYNG hits: chained anchors, then the ends aligned (project_end_align, src/syng_transitive.rs:438)
    for xb in (xs[0] - 12.5, xs[-1] + 12.5): line(xb, y - 10, xb, y + 10, INK, 2.2)
t(430, 296, "align the ends", S, SLATE)
for y, x1, name, hit in ((YS, 506, "S288C", [366, 386, 406]), (YA, 470, "A", occ[YA]), (YB, 422, "B", occ[YB])):
    r(256, y - 4, x1 - 256, 8, GREY); t(248, y + 6, name, S, SLATE, "end", True)
    for cx in range(266, x1 - 4, 20) if y == YS else sorted(set(range(268, x1 - 4, 20)) | set(hit)):
        if y != YS and cx not in hit and any(abs(cx - h) < 14 for h in hit): continue
        circ(cx, y, C[0] if cx in hit else "#ffffff", C[0] if cx in hit else SLATE)
# the lanes merge
line(522, 84, 546, 84); line(522, 248, 546, 248); line(546, 84, 546, 248); group("lanes", k0)
line(546 + DX["lanes"], 166, 570 + DX["project"], 166, arrow=True); k0 = len(o)
# 2 projection (project_target_range_through_alignment, src/impg.rs:3529-3640 at 32933b8): the alignment is a long homologous
# block (band); impg walks its CIGAR ops, advancing S288C and A positions (deletions move only S288C, insertions only A), and keeps
# the A positions where the requested region starts and ends. The zoom shows the region's columns: 3M 1D 3M 3I 3M around a region of
# 6 S288C bases, which the CIGAR maps to 8 A bases.
t(582, 22, "2  project the region", SH, INK, bold=True)
YS2, YA2 = 66, 132  # steps 2, 3 and Output span the height of step 1 (both lanes)
o.append(f'<path d="M604,{YS2 + 8} L800,{YS2 + 8} L796,{YA2} L600,{YA2} z" fill="{INK}" fill-opacity="0.08"/>')  # the whole alignment
OPS = "MMMDMMMIIIMMM"; CW, X0, YT, YQ = 12, 632, 186, 220
REG = range(2, 8)  # region: S288C bases 2-7 of the zoom
RS, RE, QS, QE = 676, 710, 672, 718  # region on S288C and its projection on A, on the bars
o.append(f'<path d="M{RS},{YS2 + 8} L{RE},{YS2 + 8} L{QE},{YA2} L{QS},{YA2} z" fill="{C[2]}" fill-opacity="0.9"/>')
r(604, YS2, 196, 8, GREY); r(600, YA2, 196, 8, GREY)
r(RS, YS2 - 3, RE - RS, 14, C[0], SLATE, 0.8); r(QS, YA2 - 3, QE - QS, 14, C[1], SLATE, 0.8)
t(596, YS2 + 9, "S288C", S, SLATE, "end", True); t(592, YA2 + 9, "A", S, SLATE, "end", True)
t(764, (YS2 + YA2) / 2 + 10, "alignment", S, SLATE, "middle")
ti = 0; exact = []
for k, op in enumerate(OPS):
    x = X0 + k * CW
    if op != "D" and min(REG) <= ti <= max(REG) and not (op == "I" and ti > max(REG)): exact.append(k)
    ti += op != "I"
ti = 0
for k, op in enumerate(OPS):
    x = X0 + k * CW
    for y, has, fill in ((YT, op != "I", C[0] if ti in REG else GREY), (YQ, op != "D", C[1] if k in exact else GREY)):
        if has: r(x, y, CW - 1.5, 12, fill, rx=1)
        else: line(x + 2, y + 6, x + CW - 3.5, y + 6, SLATE, 1.6)
    if op == "M": line(x + CW / 2 - 0.75, YT + 13, x + CW / 2 - 0.75, YQ - 1, GREY, 1)
    ti += op != "I"
o.append(f'<rect x="{X0 - 6}" y="{YT - 8}" width="{len(OPS) * CW + 10}" height="{YQ - YT + 28}" rx="4" fill="none" stroke="{SLATE}" stroke-width="1.2"/>')
for xa, xb in ((QS, X0 - 6), (QE, X0 + len(OPS) * CW + 4)): line(xa, YA2 + 11, xb, YT - 8, SLATE, 1, "3 3")  # zoom
t(X0 - 12, YT + 11, "6 bp", S, SLATE, "end"); t(X0 - 12, YQ + 11, "8 bp", S, SLATE, "end")
t(710, 290, "the CIGAR refines the ends", S, SLATE, "middle")
group("project", k0); line(812 + DX["project"], 166, 830 + DX["hop"], 166, arrow=True); k0 = len(o)
# 3 transitive
X3 = 868
t(834, 22, "3  hop by hop", SH, INK, bold=True); t(858, 44, "optional", S, SLATE)
band(X3 + 36, X3 + 72, 87, X3 + 24, X3 + 62, 222, C[2])
seq(X3, 76, 100, "B", (X3 + 36, X3 + 72), 1); seq(X3, 225, 100, "C", (X3 + 24, X3 + 62), 2)
t(X3 + 48, 270, "query the new", S, SLATE, "middle"); t(X3 + 48, 290, "regions again", S, SLATE, "middle")
group("hop", k0); line(972 + DX["hop"], 166, 990 + DX["out"], 166, arrow=True); k0 = len(o)
# output: merged homologous regions, their sequences or their graph
t(994, 22, "Output", SH, INK, bold=True)
for k, kind in enumerate(("BED", "FASTA", "GFA")): o.append(icon(kind, 996 + k * 66, 126))
t(1092, 270, "merged regions,", S, SLATE, "middle"); t(1092, 290, "sequences or graph", S, SLATE, "middle"); group("out", k0)
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
       f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{SLATE}"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(o) + "</svg>")
open("query.svg", "w").write(svg)
print(f"[{time.strftime('%F %T %Z')}] wrote query.svg, {len(o)} elements, {W}x{H} px", file=sys.stderr)
for ext, opt in (("pdf", []), ("png", ["--export-dpi=300"])):
    subprocess.run(["inkscape", "query.svg", f"--export-type={ext}", f"--export-filename=query.{ext}", "--export-text-to-path"] + opt, check=True)
    print(f"[{time.strftime('%F %T %Z')}] wrote query.{ext}", file=sys.stderr)
