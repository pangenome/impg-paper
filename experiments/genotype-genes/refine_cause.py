#!/usr/bin/env python3
"""Why PAF refine and SYNG refine disagree on a region (13-refine-compare.sh).
windows PRE.bed PAF.refine.tsv SYNG.refine.tsv > CAUSE.bed
  For every region whose refined window or support after refine differs, writes its pre-refine window and both refined
  windows (labels pre, paf, syng), each whole and as its first and last 2 kb, named LABEL|WINDOW|PART.
cause PRE.bed PAF.refine.tsv SYNG.refine.tsv SYNG_NOMERGE.refine.tsv PREFIX > COMPARE.tsv
  Reads PREFIX.cause.{paf,syng,syng_gap1k,syng_nomerge}.support.bed (refine --max-extension 0 on CAUSE.bed) and
  PREFIX.cause.paf.bedpe (PAF pieces, impg query -d 0). For each window, each haplotype that spans on one input and not
  the other gets a class.
  SYNG spans, PAF does not:
    syng_chain_bridge  it no longer spans with --syng-max-chain-gap 1000: a SYNG chain joins syncmer blocks across a gap
                       of 1-30 kb where the PAF has separate records or none (as MAL1.core with ABA#0, refine-syng)
    refine_merge       it spans with chain gap 1000 but not with --no-merge: refine joins SYNG pieces within -d 200000
                       on the homolog axis, and the PAF pieces of that haplotype are not joined the same way
    syng_edge_only     it spans with chain gap 1000 and with --no-merge: one short SYNG chain covers an edge the PAF
                       does not reach
  PAF spans, SYNG does not: syng_misses_edge (no SYNG homolog covers 1 kb of that 2 kb edge) or syng_split.
  For SYNG-only haplotypes the PAF pieces of that haplotype in the window are summarised: the edges they reach and the
  largest gap between consecutive pieces of one contig on the region axis, with the gap on the homolog axis."""
import sys, collections
EDGE, GAP = 2000, 30000
def log(m): print(m, file=sys.stderr, flush=True)
def rows(p): return [l.rstrip('\n').split('\t') for l in open(p) if l.strip() and not l.startswith('#')]
def refine(p): return {f[3]: (f[0], int(f[1]), int(f[2]), int(f[4]), int(f[5])) for f in rows(p)}
def hap(c): return '#'.join(c.split('#')[:2])
mode, pre_p, paf_p, syn_p = sys.argv[1:5]
pre = {f[3]: (f[0], int(f[1]), int(f[2])) for f in rows(pre_p)}
paf, syn = refine(paf_p), refine(syn_p)
assert set(pre) == set(paf) == set(syn), 'region labels differ between the inputs'
def differs(k): return paf[k][:3] != syn[k][:3] or paf[k][4] != syn[k][4]
diff = [k for k in pre if differs(k)]
def windows(k):
    w = {'pre': pre[k], 'paf': paf[k][:3], 'syng': syn[k][:3]}
    return w
if mode == 'windows':
    n = 0
    for k in diff:
        for wn, (c, s, e) in windows(k).items():
            for part, (a, b) in (('whole', (s, e)), ('left', (s, s + EDGE)), ('right', (e - EDGE, e))):
                print(f'{c}\t{a}\t{b}\t{k}|{wn}|{part}'); n += 1
    log(f'{len(pre)} regions, {len(diff)} with a different window or support after refine (PAF vs SYNG), {n} cause windows')
    sys.exit()
nom = refine(sys.argv[5]); P = sys.argv[6]
def spans(p):
    d = collections.defaultdict(dict)
    for f in rows(p):
        h = hap(f[0])
        if h != 'S288C#0': d[f[3]].setdefault(h, []).append((f[0], int(f[1]), int(f[2])))
    return d
sp = {i: spans(f'{P}.cause.{i}.support.bed') if diff else {} for i in ('paf', 'syng', 'syng_gap1k', 'syng_nomerge')}
pieces = collections.defaultdict(list)   # window name -> PAF pieces (contig, qs, qe, ts, te)
if diff:
    for f in rows(f'{P}.cause.paf.bedpe'): pieces[f[6]].append((f[0], int(f[1]), int(f[2]), int(f[4]), int(f[5])))
def paf_pieces(k, wn, h):
    c, s, e = windows(k)[wn]; ps = sorted((x for x in pieces[f'{k}|{wn}|whole'] if hap(x[0]) == h), key=lambda x: (x[0], x[3]))
    if not ps: return 'PAF: no piece in the window'
    reach = [n for n, (a, b) in (('left', (s, s + EDGE)), ('right', (e - EDGE, e))) if any(min(x[4], b) - max(x[3], a) >= 1000 for x in ps)]
    best = None
    for x, y in zip(ps, ps[1:]):
        if x[0] == y[0] and (best is None or y[3] - x[4] > best[0]): best = (y[3] - x[4], max(y[1] - x[2], x[1] - y[2], 0), x, y)
    t = f'PAF: {len(ps)} pieces on {len({x[0] for x in ps})} contigs, edges reached {"+".join(reach) or "none"}, region-axis span {min(x[3] for x in ps)}-{max(x[4] for x in ps)}'
    if best: t += f', largest gap region axis {best[0]} bp ({c}:{best[2][4]}-{best[3][3]}) / homolog axis {best[1]} bp ({best[2][0]}:{best[2][1]}-{best[2][2]} then {best[3][1]}-{best[3][2]})'
    return t
print('label\tpre\tpaf_window\tpaf_support\tsyng_window\tsyng_support\tsyng_nomerge_window\tsyng_nomerge_support\twhat_differs\tcauses')
cls = collections.Counter(); nbridge = 0
for k in sorted(pre):
    p, s, q = paf[k], syn[k], nom[k]; fmt = lambda x: f'{x[0]}:{x[1]}-{x[2]}'
    what = ','.join(w for w, d in (('window', p[:3] != s[:3]), ('support', p[4] != s[4])) if d)
    causes = []; rc = set(); rb = False
    if k in diff:
        for wn in windows(k):
            g = lambda inp, part: set(sp[inp].get(f'{k}|{wn}|{part}', {}))
            for h in sorted(g('syng', 'whole') ^ g('paf', 'whole')):
                yes, no = ('syng', 'paf') if h in g('syng', 'whole') else ('paf', 'syng')
                if yes == 'syng':
                    c = 'syng_chain_bridge' if h not in g('syng_gap1k', 'whole') else 'refine_merge' if h not in g('syng_nomerge', 'whole') else 'syng_edge_only'
                    txt = f'{c} ({paf_pieces(k, wn, h)})'; rb |= c == 'syng_chain_bridge'
                else:
                    miss = [e for e in ('left', 'right') if h not in g('syng', e)]
                    c = 'syng_misses_edge' if miss else 'syng_split'; txt = c + (f' {"+".join(miss)}' if miss else '')
                causes.append(f'{wn}:{h} {txt}'); rc.add(c)
        if not causes: causes.append('no haplotype differs on the same window (window choice only)'); rc.add('window_choice_only')
        for c in rc: cls[c] += 1
        nbridge += rb
    print(f'{k}\t{fmt(pre[k])}\t{fmt(p)}\t{p[3]}>{p[4]}\t{fmt(s)}\t{s[3]}>{s[4]}\t{fmt(q)}\t{q[3]}>{q[4]}\t{what or "none"}\t{"; ".join(causes) or "."}')
log(f'{len(pre)} regions: {len(diff)} differ (window {sum(paf[k][:3] != syn[k][:3] for k in pre)}, support after refine {sum(paf[k][4] != syn[k][4] for k in pre)}); '
    f'regions by cause class: {dict(sorted(cls.items()))}; regions with at least one haplotype in syng_chain_bridge (spans with --syng-max-chain-gap {GAP}, not with 1000): {nbridge}')
