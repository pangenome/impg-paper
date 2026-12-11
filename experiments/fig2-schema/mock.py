# Fig. 2a: how impg query works. A region on one sequence plus alignments (or SYNG); 1 the alignments that overlap the
# region come from the interval tree of that sequence; 2 the region is projected through each one onto the other
# sequences; 3 with -x the projected regions are queried again, hop by hop, up to -m hops (default 2); the results
# closer than -d bp are merged and written as -o bed/paf, fasta or gfa. Steps and options from impg d98a430
# (src/impg.rs query, query_transitive_bfs; src/main.rs Query, QueryOpts, TransitiveOpts, Output formats).
# Writes query.svg, and .pdf and .png through Inkscape. Smallest font 15 px: 6.3 pt when the 1190 px width is 6.94 in.
import subprocess, sys, time
C = ["#c8491a", "#e08a68", "#f2c4b2"]; INK = "#161b22"; ORANGE = "#a83d12"; GREY = "#c9d0d9"; SLATE = "#4a5563"
o = []
def t(x, y, s, size=16, fill=INK, anchor="start", bold=False, mono=False):
    f = "DejaVu Sans Mono, monospace" if mono else "Liberation Sans, Arial, sans-serif"
    o.append(f'<text x="{x}" y="{y}" font-family="{f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{700 if bold else 400}">{s}</text>')
def r(x, y, w, h, fill, stroke="none", sw=1, rx=2):
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def line(x1, y1, x2, y2, c=SLATE, w=2, dash=None, arrow=False):
    d = f' stroke-dasharray="{dash}"' if dash else ""; m = ' marker-end="url(#a)"' if arrow else ""
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"{d}{m}/>')
def band(x1, x2, y1, u1, u2, y2, fill):  # projection: [x1, x2] at y1 onto [u1, u2] at y2
    o.append(f'<path d="M{x1},{y1} L{x2},{y1} L{u2},{y2} L{u1},{y2} z" fill="{fill}" fill-opacity="0.75" stroke="none"/>')
def seq(x, y, w, name, reg=None, col=0):  # a sequence bar with its name, and a region on it
    r(x, y, w, 8, GREY); t(x - 8, y + 9, name, 15, SLATE, "end", True)
    if reg: r(reg[0], y - 3, reg[1] - reg[0], 14, C[col], SLATE, 0.8)
def doc(x, y, label, rows):  # file icon 46x56
    o.append(f'<path d="M{x},{y} h32 l14,14 v42 h-46 z" fill="#ffffff" stroke="{SLATE}" stroke-width="1.6"/><path d="M{x+32},{y} v14 h14" fill="none" stroke="{SLATE}" stroke-width="1.6"/>')
    for k, i in enumerate(rows): r(x + 7, y + 17 + k * 8, 32, 5, C[i], SLATE, 0.5)
    t(x + 23, y + 51, label, 15, SLATE, "middle", True)
def node(x, y, w, i): r(x, y - 7, w, 14, C[i], SLATE, 0.8)

W, H = 1190, 268
# input
r(4, 46, 188, 196, "#f6f7f9", SLATE, 1.2, 6)
t(98, 70, "Region", 15, INK, "middle", True); t(98, 89, "-r seq:start-end", 15, ORANGE, "middle", mono=True)
t(98, 108, "or -b regions.bed", 15, ORANGE, "middle", mono=True); t(98, 127, "CUP1, S288C chrVIII", 15, SLATE, "middle")
t(98, 160, "+ alignments", 15, INK, "middle", True); t(98, 179, "PAF, 1ALN, TPA", 15, SLATE, "middle")
t(98, 202, "or syncmer graph", 15, INK, "middle", True); t(98, 221, "SYNG", 15, SLATE, "middle")
line(194, 140, 216, 140, SLATE, 2, None, True)
# 1 overlapping alignments
X1 = 290
t(222, 30, "1  find the alignments", 17, INK, bold=True)
seq(X1, 62, 150, "S288C", (X1 + 52, X1 + 98))
for k, (a, b) in enumerate([(X1 + 4, X1 + 46), (X1 + 30, X1 + 80), (X1 + 70, X1 + 140), (X1 + 104, X1 + 148), (X1 + 60, X1 + 118)]):
    hit = a < X1 + 98 and b > X1 + 52
    line(a, 98 + k * 16, b, 98 + k * 16, C[0] if hit else GREY, 6)
line(X1 + 52, 52, X1 + 52, 180, INK, 1.2, "4 4"); line(X1 + 98, 52, X1 + 98, 180, INK, 1.2, "4 4")
t(X1 + 75, 206, "interval tree of the", 15, SLATE, "middle"); t(X1 + 75, 224, "region's sequence", 15, SLATE, "middle")
t(X1 + 75, 250, "SYNG: syncmer hits", 15, SLATE, "middle")
line(450, 140, 478, 140, SLATE, 2, None, True)
# 2 projection through each alignment
X2 = 560
t(490, 30, "2  project the region", 17, INK, bold=True)
band(X2 + 50, X2 + 94, 73, X2 + 34, X2 + 82, 129, C[2]); band(X2 + 50, X2 + 94, 73, X2 + 60, X2 + 100, 189, C[2])
seq(X2, 62, 140, "S288C", (X2 + 50, X2 + 94)); seq(X2, 132, 140, "A", (X2 + 34, X2 + 82), 1); seq(X2, 192, 140, "B", (X2 + 60, X2 + 100), 1)
t(X2 + 70, 230, "through each alignment's", 15, SLATE, "middle"); t(X2 + 70, 248, "CIGAR onto A, B", 15, SLATE, "middle")
line(712, 140, 740, 140, SLATE, 2, None, True)
# 3 transitive
X3 = 790
t(752, 30, "3  hop by hop", 17, INK, bold=True); t(775, 48, "optional", 15, SLATE)
band(X3 + 44, X3 + 84, 73, X3 + 30, X3 + 74, 129, C[2])
seq(X3, 62, 120, "B", (X3 + 44, X3 + 84), 1); seq(X3, 132, 120, "C", (X3 + 30, X3 + 74), 2)
t(X3 + 60, 178, "-x: query the new", 15, ORANGE, "middle", mono=True); t(X3 + 60, 196, "regions again", 15, SLATE, "middle")
t(X3 + 60, 222, "-m: at most", 15, ORANGE, "middle", mono=True); t(X3 + 60, 240, "2 hops (default)", 15, SLATE, "middle")
line(924, 140, 952, 140, SLATE, 2, None, True)
# output
t(964, 30, "Output", 17, INK, bold=True)
t(964, 52, "-d: merge results", 15, ORANGE, mono=True); t(964, 70, "closer than d bp", 15, SLATE)
doc(966, 88, "BED", [0, 1, 2]); t(989, 166, "-o bed", 15, ORANGE, "middle", mono=True); t(989, 184, "-o paf", 15, ORANGE, "middle", mono=True)
doc(1040, 88, "FA", [0, 1]); t(1063, 166, "-o fasta", 15, ORANGE, "middle", mono=True)
X4 = 1112
for a, b, c, d in [(X4 + 12, 116, X4 + 28, 102), (X4 + 44, 102, X4 + 60, 116), (X4 + 12, 116, X4 + 30, 130), (X4 + 42, 130, X4 + 60, 116)]: line(a, b, c, d, SLATE, 1.4)
node(X4, 116, 12, 0); node(X4 + 26, 102, 20, 1); node(X4 + 28, 130, 14, 2); node(X4 + 58, 116, 12, 0)
t(X4 + 36, 166, "-o gfa", 15, ORANGE, "middle", mono=True)
t(1074, 220, "homologous regions,", 15, SLATE, "middle"); t(1074, 238, "their sequences,", 15, SLATE, "middle"); t(1074, 256, "or their graph", 15, SLATE, "middle")
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
       f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{SLATE}"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(o) + "</svg>")
open("query.svg", "w").write(svg)
print(f"[{time.strftime('%F %T %Z')}] wrote query.svg, {len(o)} elements, {W}x{H} px", file=sys.stderr)
for ext, opt in (("pdf", []), ("png", ["--export-dpi=300"])):
    subprocess.run(["inkscape", "query.svg", f"--export-type={ext}", f"--export-filename=query.{ext}", "--export-text-to-path"] + opt, check=True)
    print(f"[{time.strftime('%F %T %Z')}] wrote query.{ext}", file=sys.stderr)
