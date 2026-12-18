# File icons shared by the schema figures (Fig. 2a, 3a): a 46 x 56 px page with a folded corner, a drawing of the format inside,
# and the format name below (18 px). BED: ranges of different lengths and offsets; FASTA: a header and sequence lines with one left
# margin; GFA: a small graph; VCF: one stripe per region colour.
C = ["#c8491a", "#e08a68", "#f2c4b2"]; SLATE = "#4a5563"; GREY = "#9aa5b1"
LABEL_PX = 18
def _r(x, y, w, h, fill, stroke="none", sw=0.6, rx=1):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
def _l(x1, y1, x2, y2): return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{SLATE}" stroke-width="1.3"/>'
def icon(kind, x, y, label=None, stripes=(0,)):
    s = [f'<path d="M{x},{y} h32 l14,14 v42 h-46 z" fill="#ffffff" stroke="{SLATE}" stroke-width="1.6"/>',
         f'<path d="M{x+32},{y} v14 h14" fill="none" stroke="{SLATE}" stroke-width="1.6"/>']
    if kind == "BED":  # ranges: start offset, length, colour
        s += [_r(x + 6 + a, y + 18 + k * 8, w, 4, C[i], rx=2) for k, (a, w, i) in enumerate([(0, 17, 0), (9, 24, 1), (3, 12, 0), (15, 19, 2)])]
    elif kind == "FASTA":  # header line, then sequence lines from the same left margin
        s += [_r(x + 7, y + 18, 13, 4, SLATE, rx=2)] + [_r(x + 7, y + 26 + k * 7, w, 3, GREY, rx=1.5) for k, w in enumerate([32, 32, 32, 20])]
    elif kind == "GFA":  # a bubble: four nodes and four edges
        nd = [(x + 5, y + 33, 0), (x + 19, y + 22, 1), (x + 19, y + 42, 2), (x + 33, y + 33, 0)]
        s += [_l(a[0] + 8, a[1] + 3, b[0], b[1] + 3) for a, b in ((nd[0], nd[1]), (nd[0], nd[2]), (nd[1], nd[3]), (nd[2], nd[3]))]
        s += [_r(nx, ny, 8, 6, C[i], SLATE, 0.6) for nx, ny, i in nd]
    elif kind == "VCF":  # one stripe per region colour
        st = min(9, 34 / len(stripes))  # up to 3 stripes 9 px apart, more fit in the same 34 px
        s += [_r(x + 7, y + (17 + k * st if len(stripes) > 1 else 27), 32, st - 3 if len(stripes) > 1 else 8, C[i] if isinstance(i, int) else i, SLATE, 0.6) for k, i in enumerate(stripes)]  # i: colour index or colour
    else:
        raise ValueError(f"file icon: unknown kind {kind}")
    s.append(f'<text x="{x + 23}" y="{y + 56 + LABEL_PX + 2}" font-family="Liberation Sans, Arial, sans-serif" font-size="{LABEL_PX}" fill="{SLATE}" '
             f'text-anchor="middle" font-weight="700">{label or kind}</text>')
    return "".join(s)
