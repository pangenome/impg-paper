#!/usr/bin/env python3
"""Draft of Figure 1 for the impg paper: inputs -> impg query kernel -> applications."""
import html, sys
esc = html.escape
OUT, SVG_OUT = sys.argv[1], sys.argv[2]

def T(x, y, s, c="", a="start"): return f'<text x="{x}" y="{y}" class="{c}" text-anchor="{a}">{esc(s)}</text>'
def R(x, y, w, h, c, rx=4): return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" class="{c}"/>'
def L(x1, y1, x2, y2, c="arr"): return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" class="{c}"/>'
def P(d, c="arr"): return f'<path d="{d}" class="{c}"/>'
def PG(pts, c): return f'<polygon points="{" ".join(f"{x},{y}" for x, y in pts)}" class="{c}"/>'
def chip(x, y, s):
    w = 24 + 10.4 * len(s)
    return R(x, y, w, 30, "chip", 15) + T(x + w / 2, y + 21, s, "mono s15", "middle"), w

# layout: the same margin PAD on all four sides
PAD, CAP = 16, 13                      # margin, cap height of the column headings
IX, IW, KX, KW, AX, AW = PAD, 240, 296, 344, 686, 394
W = AX + AW + PAD
HY, Y0, GAP, N = PAD + CAP, PAD + CAP + 13, 8, 7
TH = 74  # compact tiles: PHR and introgression share one tile
BOT = Y0 + N * TH + (N - 1) * GAP
H, MID = BOT + PAD, (Y0 + BOT) / 2

b = []
# ---- inputs ----
b.append(T(IX + IW / 2, HY, "Inputs", "h", "middle"))
IG = 14.5
IH = (BOT - Y0 - 2 * IG) / 3
tops = [Y0 + k * (IH + IG) for k in range(3)]
def panel(top, title, chips):
    out = [R(IX, top, IW, IH, "panel", 8), T(IX + 16, top + 28, title, "tt")]
    x = IX + 16
    for c_ in chips:
        c, w = chip(x, top + IH - 43, c_); out.append(c); x += w + 8
    return out
t = tops[0]
b += panel(t, "Sequences", ["FASTA", "AGC"])
for i, (n, w) in enumerate(zip("ABCDE", (190, 168, 182, 156, 176))):
    b += [T(IX + 24, t + 55 + i * 19, n, "mono b", "middle"), R(IX + 34, t + 43 + i * 19, w, 14, "seq", 2)]
t = tops[1]
b += panel(t, "Pairwise alignments", ["PAF", "1ALN", "TPA"])
b += [R(IX + 16, t + 44, 208, 16, "seq", 2), PG([(IX + 44, t + 60), (IX + 208, t + 60), (IX + 224, t + 112), (IX + 30, t + 112)], "alnb"), R(IX + 16, t + 112, 208, 16, "seq", 2)]
t = tops[2]
b += panel(t, "Syncmer graph", ["SYNG"])
nodes = [(IX + 28 + dx, t + 86 + dy) for dx, dy in [(0, 0), (46, 0), (92, -30), (92, 30), (138, 0), (184, 0)]]
for a, c, cl in [(0, 1, "pa"), (1, 2, "pa"), (2, 4, "pa"), (4, 5, "pa"), (1, 3, "pb"), (3, 4, "pb")]:
    b.append(L(nodes[a][0] + 11, nodes[a][1], nodes[c][0] - 11, nodes[c][1], cl))
b += [R(cx - 11, cy - 11, 22, 22, "k", 3) for cx, cy in nodes]
# ---- kernel ----
ky, KH, kc = Y0, BOT - Y0, KX + KW / 2
for top in tops:
    ys = top + IH / 2
    b.append(P(f"M{IX + IW + 2},{ys} L{KX},{ys}"))
b += [T(kc, HY, "Kernel", "h", "middle"), R(KX, ky, KW, KH, "kernel", 12),
      T(KX + 16, ky + 27, "Region projection", "tt"),
      T(KX + 16, ky + 52, "project a region across sequences", "s15"),
      T(KX + 16, ky + 77, "query", "mono s15 cmd")]
x0, bw = KX + 36, 214
ys_ = [ky + 98 + i * (KH - 98 - 30) / 4 for i in range(5)]
hits = [(107, 158), (61, 168), (80, 171), (46, 184), (88, 161)]
for i, (n, y) in enumerate(zip("ABCDE", ys_)):
    b += [T(x0 - 14, y + 13, n, "mono b", "middle"), R(x0, y, bw, 16, "seq", 2), R(x0 + hits[i][0], y, hits[i][1] - hits[i][0], 16, "k", 2)]
    if i:
        (p0, p1), (q0, q1), top = hits[i - 1], hits[i], ys_[i - 1] + 16
        b += [PG([(x0 + max(0, p0 - 35), top), (x0 + min(bw, p1 + 35), top), (x0 + min(bw, q1 + 35), y), (x0 + max(0, q0 - 35), y)], "alnb"),
              L(x0 + p0, top, x0 + q0, y, "kd"), L(x0 + p1, top, x0 + q1, y, "kd")]
hx = KX + KW - 46
mids = [(ys_[i] + 16 + ys_[i + 1]) / 2 for i in range(4)]
for k in (1, 2):
    b.append(T(hx, mids[k] + 5, "hop", "s14", "middle"))
for k in (0, 3):
    b += [T(hx, mids[k] - 4, "transitive", "s14", "middle"), T(hx, mids[k] + 16, "hop", "s14", "middle")]
b += [R(x0 + hits[2][0], ys_[2] - 2, hits[2][1] - hits[2][0], 20, "start", 3), T(hx, ys_[2] + 4, "input", "s14 b", "middle"), T(hx, ys_[2] + 24, "region", "s14 b", "middle")]
# ---- applications ----
apps = [
    ("Graph building", "local graph and variants", "query→graph→gfa2vcf", "graph"),
    ("Partitioning", "split and lace regions", "partition→lace", "part"),
    ("Genotyping", "call haplotype pairs", "map→genotype", "geno"),
    ("Similarity", "region identity and PCA", "similarity", "sim"),
    ("Conservation", "homologs per window", "depth", "cons"),
    ("PHR and introgression", "best homolog elsewhere", "untangle", "phrintro"),
    ("Refinement", "optimize boundaries", "refine", "ref"),
]
# sketch centre in its own coordinates (gx = 22, gy = 0)
MIDS = {"graph": (56, 28), "part": (56, 24), "geno": (58, 23), "sim": (58, 26), "cons": (55, 26), "phr": (46, 28), "ref": (56, 25), "phrintro": (58, 28)}
b.append(T(AX + AW / 2, HY, "Applications", "h", "middle"))
SC = 1.05
for i, (t, d, cmd, kind) in enumerate(apps):
    y = Y0 + i * (TH + GAP)
    b += [R(AX, y, AW, TH, "app", 8), T(AX + 16, y + 24, t, "tt"), T(AX + 16, y + 46, d, "s15"), T(AX + 16, y + 67, cmd, "mono s15 cmd")]
    mx, my_ = MIDS[kind]
    b.append(f'<g transform="translate({AX + AW - 82 - SC * mx},{y + TH / 2 - SC * my_}) scale({SC})">')
    gx, gy = 22, 0
    if kind == "cons":
        for j, (h, d) in enumerate(zip([50, 48, 51, 45, 32, 10, 24, 49, 51, 50, 42, 51], [0, 0, 12, 0, 8, 0, 0, 0, 18, 0, 10, 0])):
            b.append(R(gx - 20 + j * 9, gy + 52 - h, 7, h - d, "k", 1))
            if d:
                b.append(R(gx - 20 + j * 9, gy + 52 - d, 7, d, "path", 1))
    elif kind == "sim":
        v = [[1, .9, .4, .3], [.9, 1, .45, .35], [.4, .45, 1, .85], [.3, .35, .85, 1]]
        for r in range(4):
            for c in range(4):
                b.append(f'<rect x="{gx-20+c*13}" y="{gy+r*13}" width="12" height="12" class="k" style="fill-opacity:{v[r][c]:.2f}"/>')
        b += [L(gx + 44, gy, gx + 44, gy + 52, "ax"), L(gx + 44, gy + 52, gx + 92, gy + 52, "ax")]
        b += [f'<circle cx="{gx+52}" cy="{gy+10}" r="4" class="k"/>', f'<circle cx="{gx+60}" cy="{gy+16}" r="4" class="k"/>',
              f'<circle cx="{gx+80}" cy="{gy+40}" r="4" class="k"/>', f'<circle cx="{gx+72}" cy="{gy+46}" r="4" class="k"/>']
    elif kind == "geno":
        h1, h2 = [1, 1, 1, 0, 1, 1, 0, 1, 1], [1, 1, 0, 0, 1, 1, 1, 1, 0]
        for c in range(9):
            x, h = gx + 22 + c * 9, 10 * (h1[c] + h2[c])
            if h:
                b.append(R(x, gy + 20 - h, 7, h, "k", 1))
            b += [R(x, gy + 25, 7, 10, "k" if h1[c] else "off", 1), R(x, gy + 39, 7, 10, "k" if h2[c] else "off", 1)]
        b += [T(gx - 27, gy + 15, "reads", "mono s10"), T(gx - 27, gy + 34, "HAP1", "mono s10"), T(gx - 27, gy + 49, "HAP2", "mono s10")]
    elif kind == "phr":
        e, bh, x0, x1 = 20, 13, gx + 14, gx + 70
        ys = [gy - 4, gy + 22, gy + 48]
        b += [PG([(x0, ys[0] + bh), (x0 + e, ys[0] + bh), (x0 + e, ys[1]), (x0, ys[1])], "band2"),
              PG([(x0, ys[1] + bh), (x0 + e, ys[1] + bh), (x1, ys[2]), (x1 - e, ys[2])], "band2")]
        for r, (ex, arm) in enumerate([(x0, "1p"), (x0, "2p"), (x1 - e, "3q")]):
            y = ys[r]
            b += [T(gx - 22, y + 11, f"chr{r+1}", "mono s10"), R(x0, y + 3.5, x1 - x0, 6, "seq", 2),
                  R(ex, y, e, bh, "k", 2), T(ex + e / 2, y + 10.8, arm, "mono s8 wtx", "middle")]
    elif kind == "part":
        cls = ["k", "k2", "k3"]
        for r, cuts in enumerate([(0, 40, 74, 110), (0, 32, 80, 110), (0, 48, 66, 110)]):
            for k in range(3):
                b.append(R(gx - 20 + cuts[k], gy + r * 8, cuts[k + 1] - cuts[k] - 1, 5, cls[k], 1))
        my = gy + 40
        for k, c in enumerate([20, 56, 92]):
            ox = gx - 20 + c - 13
            for x1, y1, x2, y2 in [(6, 0, 10, -7), (6, 0, 10, 7), (16, -7, 20, 0), (16, 7, 20, 0)]:
                b.append(L(ox + x1, my + y1, ox + x2, my + y2, "ax"))
            for nx, ny in [(0, 0), (10, -7), (10, 7), (20, 0)]:
                b.append(R(ox + nx, my + ny - 3, 6, 6, cls[k], 1))
            if k:
                b.append(L(ox - 10, my, ox, my, "lnk2"))
    elif kind == "phrintro":
        e, bh, x0, x1 = 20, 13, gx - 20, gx + 30
        ys = [gy - 4, gy + 22, gy + 48]
        b += [PG([(x0, ys[0] + bh), (x0 + e, ys[0] + bh), (x0 + e, ys[1]), (x0, ys[1])], "band2"),
              PG([(x0, ys[1] + bh), (x0 + e, ys[1] + bh), (x1, ys[2]), (x1 - e, ys[2])], "band2")]
        for r, (ex, arm) in enumerate([(x0, "1p"), (x0, "2p"), (x1 - e, "3q")]):
            y = ys[r]
            b += [R(x0, y + 3.5, x1 - x0, 6, "seq", 2), R(ex, y, e, bh, "k", 2), T(ex + e / 2, y + 10.8, arm, "mono s8 wtx", "middle")]
        for r in range(3):
            y = gy + 4 + r * 19
            b.append(R(gx + 44, y + 2, 48, 8, "path" if r == 2 else "k", 2))
            if r == 1:
                b.append(R(gx + 58, y + 2, 20, 8, "path", 0))
        b += [PG([(gx + l, gy + 14), (gx + r_, gy + 14), (gx + r_, gy + 25), (gx + l, gy + 25)], "band2") for l, r_ in ((44, 58), (78, 92))]
        b.append(f'<polygon points="{gx+58},{gy+33} {gx+78},{gy+33} {gx+70},{gy+44} {gx+50},{gy+44}" class="path" style="fill-opacity:.25"/>')
    elif kind == "ref":
        b += [R(gx - 20, gy + 4, 110, 8, "seq", 2), R(gx - 2, gy + 4, 78, 8, "halo", 2), R(gx + 20, gy + 4, 30, 8, "k", 2), R(gx + 20, gy + 2.5, 30, 11, "start sm", 2.5)]
        b += [L(gx - 2, gy - 2, gx - 2, gy + 53, "kd"), L(gx + 76, gy - 2, gx + 76, gy + 53, "kd")]
        for r, segs in enumerate([[(0, 110)], [(0, 24), (34, 110)], [(0, 110)]]):
            for x0, x1 in segs:
                b.append(R(gx - 20 + x0, gy + 20 + r * 11, x1 - x0, 6, "seq", 2))
    else:
        nd = [(-22, 24, 12), (-6, 24, 10), (12, 6, 26), (20, 42, 8), (46, 24, 12), (64, 24, 26)]
        for a, c in [(0, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]:
            b.append(L(gx + nd[a][0] + nd[a][2], gy + nd[a][1] + 4, gx + nd[c][0], gy + nd[c][1] + 4, "ax"))
        for x0, ny, w in nd:
            b.append(R(gx + x0, gy + ny, w, 8, "k", 1))
        for r, (route, cls) in enumerate([([0, 1, 2, 4, 5], "pa"), ([0, 1, 3, 4, 5], "pb")]):
            pts = []
            for n in route:
                x0, ny, w = nd[n]; yy = gy + ny + (-4 if r == 0 else 12)
                pts += [f"{gx + x0},{yy}", f"{gx + x0 + w},{yy}"]
            b.append(f'<polyline points="{" ".join(pts)}" class="{cls} thin"/>')
    b.append("</g>")
    ym, x = Y0 + i * (TH + GAP) + TH / 2, KX + KW
    b.append(P(f"M{x},{ym} L{AX},{ym}"))
fig = (f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Draft Figure 1: inputs, impg query kernel and seven applications">'
       f'<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#4a5563"/></marker></defs>'
       + "".join(b) + "</svg>")

rows = [
    ("Graph building", "Che forma ha il grafo locale di un locus nei 235 aplotipi?", "impg query, poi impg graph, poi impg gfa2vcf, su loci scelti", "da fare"),
    ("Partitioning", "In quanti loci omologhi si divide il pangenoma, e si ricompone senza perdere basi?", "impg partition -w -d, grafo per partizione, impg lace", "da fare"),
    ("Genotyping", "Quale coppia di aplotipi del pannello spiega meglio le letture di un campione?", "impg map -o pack sull'indice y235, poi impg genotype cos", "da fare, servono letture di un campione"),
    ("Similarity", "Quanto sono simili gli aplotipi in un locus, e si separano per clade?", "impg similarity --gfa-engine poa (o --fast) --pca su loci scelti", "da fare"),
    ("Conservation analysis", "Quali regioni di S288C hanno un omologo in quasi tutti i 235 aplotipi, e quali solo in pochi?", "impg depth (PR #125, non ancora in main) su S288C#0", "da fare, serve portare depth su main"),
    ("PHR calling", "Esistono regioni il cui omologo sta su un cromosoma diverso (non omologo)?", "impg query -x su ogni cromosoma, tenere i risultati su cromosomi diversi da quello di partenza", "da fare"),
    ("Refinement", "Quanto bisogna allargare un locus perché quasi tutti gli aplotipi lo coprano da un capo all'altro?", "impg refine --pansn-mode haplotype su loci scelti", "da fare"),
]
table = "".join(f"<tr><td>{esc(a)}</td><td>{esc(q)}</td><td><code>{esc(c)}</code></td><td>{esc(s)}</td></tr>" for a, q, c, s in rows)

page = f"""<!DOCTYPE html>
<html lang="it"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Bozza Figura 1 impg</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@400;600&display=swap">
<style>
/* VOICE clinical, a manuscript figure on its board
   IDEA the figure as it will print, framed on a light table
   PICTURE the Figure 1 draft, full width
   COLOUR white paper, ink, one orange for the kernel and projected ranges
   TYPE IBM Plex Sans and Mono, LAYOUT one column: figure, data, table, questions */
:root{{color-scheme:light dark;--bg:light-dark(#eef1f4,#11161c);--ink:light-dark(#141b23,#e4e9ef);--mut:light-dark(#56616e,#98a4b2);--line:light-dark(#d2d8df,#2a3340);--card:light-dark(#ffffff,#18202a);--k:#c9481a}}
:root[data-theme=light]{{color-scheme:light}}:root[data-theme=dark]{{color-scheme:dark}}
*{{box-sizing:border-box;min-width:0}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "IBM Plex Sans",system-ui,sans-serif;overflow-x:clip}}
.band{{padding:clamp(24px,4vw,56px) max(5vw,16px);max-width:1240px;margin:0 auto}}
h1{{font-size:clamp(28px,4vw,40px);line-height:1.1;margin:0 0 10px;text-wrap:balance}}
h2{{font-size:22px;margin:0 0 10px}}
p{{max-width:72ch;margin:0 0 12px}}
.paper{{background:#fff;border-radius:10px;padding:16px;overflow-x:auto;box-shadow:0 1px 3px rgb(0 0 0/.12)}}
.paper img{{display:block;width:100%;min-width:760px;height:auto}}
.cap{{color:var(--mut);font-size:14px;margin-top:10px;max-width:none}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,320px),1fr));gap:16px}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px 18px}}
.card dl{{margin:0;display:grid;grid-template-columns:auto 1fr;gap:4px 14px;font-size:14px}}
.card dt{{color:var(--mut)}}.card dd{{margin:0;font-variant-numeric:tabular-nums}}
code{{font-family:"IBM Plex Mono",monospace;font-size:13px;overflow-wrap:anywhere}}
table{{width:100%;border-collapse:collapse;font-size:14px;background:var(--card);border-radius:10px;overflow:hidden}}
th,td{{text-align:left;padding:10px 12px;border-bottom:1px solid var(--line);vertical-align:top}}
th{{font-weight:600;color:var(--mut)}}
/* figure (print colours, fixed) */
.paper text{{font-family:"IBM Plex Sans",Arial,sans-serif;font-size:19px;fill:#141b23}}
.paper .mono{{font-family:"IBM Plex Mono",monospace}}.paper .s15{{font-size:18px}}.paper .s14{{font-size:17px}}.paper .s10{{font-size:13px}}
.paper .b{{font-weight:600}}.paper .h{{font-size:22px;font-weight:600}}.paper .tt{{font-size:20px;font-weight:600}}
.paper .mut{{fill:#5a6472}}.paper .cmd{{fill:#a33a12}}.paper .kt{{font-size:30px;font-weight:600}}
.panel{{fill:#fff;stroke:#cfd6de}}.app{{fill:#fff;stroke:#cfd6de}}.tbdbox{{stroke-dasharray:5 4;stroke:#8a94a1}}
.start{{fill:none;stroke:#141b23;stroke-width:2.5}}.halo{{fill:#f0b49c}}.sm{{stroke-width:2.1}}.kernel{{fill:#fff;stroke:#c9481a;stroke-width:2.5}}
.seq{{fill:#c7cfd8}}.k{{fill:#c9481a}}.k2{{fill:#c9481a;fill-opacity:.6}}.k3{{fill:#c9481a;fill-opacity:.3}}.off{{fill:#fff;stroke:#8a94a1}}
.paper .alnb{{fill:#141b23;fill-opacity:.07}}.band3{{fill:none;stroke:#c9481a;stroke-opacity:.18;stroke-width:18}}.band2{{fill:#c9481a;fill-opacity:.15}}
.chip{{fill:#fff;stroke:#8a94a1}}
.arr{{stroke:#4a5563;stroke-width:1.5;fill:none;marker-end:url(#ah)}}
.pa{{stroke:#4a5563;stroke-width:2;fill:none}}.pb{{stroke:#4a5563;stroke-width:2;stroke-dasharray:5 3;fill:none}}.wt{{fill:#fff}}.paper .wtx{{fill:#fff;font-weight:600}}.paper .s8{{font-size:12.5px}}.thin{{stroke-width:1.2}}.lnk2{{stroke:#111;stroke-width:2}}.lnk{{stroke:#4a5563;stroke-width:1.2;fill:none}}.path{{fill:#4a5563}}.kd{{stroke:#c9481a;stroke-width:1.2;stroke-dasharray:4 3;fill:none}}.ax{{stroke:#8a94a1;stroke-width:1.2}}
@media(max-width:600px){{table{{font-size:13px}}th:nth-child(3),td:nth-child(3){{display:none}}}}
</style></head><body>
<div class="band">
<h1>Bozza della Figura 1</h1>
<p>Il kernel <code>impg query</code> sta al centro. A sinistra i tre input: sequenze (FASTA, AGC), allineamenti a coppie (PAF, 1ALN, TPA) e grafo di syncmer (syng). A destra le applicazioni. La figura non nomina dataset: il lievito compare solo nei pannelli dei risultati. Le etichette sono in inglese perché la figura va nel paper.</p>
<div class="paper"><img src="fig1-overview.svg" alt="Draft Figure 1: inputs, impg query kernel and seven applications"></div>
<p class="cap">Didascalia provvisoria. impg legge le sequenze (FASTA o AGC) e, per collegarle, allineamenti a coppie (PAF, 1ALN, TPA) oppure un grafo di syncmer chiusi in cui ogni sequenza è un percorso (syng). Il kernel <code>impg query</code> proietta una regione di C sulle sequenze allineate a C (hop, B e D), e con <code>-x</code> continua dalle sequenze raggiunte (transitive hop, A ed E). Ogni applicazione è una serie di query. Gli schizzi delle applicazioni non vengono da dati.</p>
</div>
<div class="band">
<h2>Cosa mostra ogni pannello sul lievito</h2>
<div style="overflow-x:auto"><table><thead><tr><th>Applicazione</th><th>Domanda biologica</th><th>Comandi</th><th>Stato</th></tr></thead><tbody>{table}</tbody></table></div>
</div>
</body></html>"""
open(OUT, "w").write(page)
if True:
    css = page.split("/* figure (print colours, fixed) */")[1].split("@media")[0].replace(".paper ", "").replace("{{", "{").replace("}}", "}")
    svg_std = fig.replace('<svg viewBox', f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox', 1)
    svg_std = svg_std.replace("<defs>", f'<style>{css}</style><rect width="{W}" height="{H}" fill="#fff"/><defs>', 1)
    open(SVG_OUT, "w").write('<?xml version="1.0" encoding="UTF-8"?>\n' + svg_std + "\n")

print("wrote", OUT)
