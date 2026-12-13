#!/usr/bin/env python3
"""Why is an LV=0 site chromosome-wide? Per-path collinearity with the reference path, and the reference intervals that
graph structures bridge (off-reference components, non-adjacent reference edges, reference node revisits).
Usage: site.py GFA VCF REFPATH POS OUTDIR   (POS = the LV=0 record to explain)"""
import sys, os, time, collections, re
gfa, vcf, refname, pos0, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
os.makedirs(out, exist_ok=True)
def log(m): print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
log(f"start: gfa {gfa}, vcf {vcf}, ref {refname}, site POS {pos0}, out {out}")
seglen, edges, paths = {}, [], {}
with open(gfa) as f:
    for line in f:
        t = line[0]
        if t == 'S':
            a = line.split('\t', 3); seglen[int(a[1])] = len(a[2].rstrip('\n'))
        elif t == 'L':
            a = line.split('\t'); edges.append((int(a[1]), a[2], int(a[3]), a[4]))
        elif t == 'P':
            a = line.split('\t'); paths[a[1]] = [(int(s[:-1]), s[-1]) for s in a[2].split(',')]
log(f"gfa: {len(seglen)} nodes, {len(edges)} edges, {len(paths)} paths")
ref = paths[refname]
roff = [0]
for n, _ in ref: roff.append(roff[-1] + seglen[n])
L = roff[-1]
rocc = collections.defaultdict(list)  # node -> ref step indices
for i, (n, o) in enumerate(ref): rocc[n].append(i)
rorient = {n: ref[ix[0]][1] for n, ix in rocc.items()}
rep = {n: ix for n, ix in rocc.items() if len(ix) > 1}
log(f"ref {refname}: {len(ref)} steps, {L} bp, {len(rocc)} distinct nodes, {len(rep)} nodes visited more than once")
def bp(i): return roff[i] + 1  # 1-based start of ref step i

# intervals (lo, hi) in ref step indices: ref steps strictly between lo and hi cannot be outermost-level boundaries
iv = []  # (lo, hi, kind, detail)
for n, ix in rep.items():
    iv.append((ix[0], ix[-1], 'ref_revisit', f"node {n} at ref steps {len(ix)}x, bp {bp(ix[0])}-{bp(ix[-1])}"))
adj = collections.defaultdict(list)
for a, ao, b, bo in edges: adj[a].append(b); adj[b].append(a)
refpair = set()
for i in range(len(ref) - 1): refpair.add((ref[i][0], ref[i + 1][0])); refpair.add((ref[i + 1][0], ref[i][0]))
for a, ao, b, bo in edges:
    if a in rocc and b in rocc and (a, b) not in refpair:
        ia, ib = min(rocc[a]), min(rocc[b])  # nearest pair of occurrences
        best = min(((abs(x - y), x, y) for x in rocc[a] for y in rocc[b]))
        iv.append((min(best[1], best[2]), max(best[1], best[2]), 'ref_edge', f"L {a}{ao} {b}{bo}"))
# connected components of off-reference nodes, and the reference steps they touch
comp, ncomp = {}, 0
for s in seglen:
    if s in rocc or s in comp: continue
    stack = [s]; comp[s] = ncomp
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in rocc and v not in comp: comp[v] = ncomp; stack.append(v)
    ncomp += 1
ctouch, csize = collections.defaultdict(list), collections.Counter()
for s, c in comp.items():
    csize[c] += seglen[s]
    for v in adj[s]:
        if v in rocc: ctouch[c].extend(rocc[v])
tipcomp = 0
for c in range(ncomp):
    t = ctouch.get(c)
    if not t: continue
    if len(set(t)) == 1: tipcomp += 1
    iv.append((min(t), max(t), 'offref_comp', f"component {c}: {csize[c]} bp off-ref, touches {len(set(t))} ref steps"))
log(f"off-ref components: {ncomp} ({sum(1 for c in range(ncomp) if c not in ctouch)} not touching ref, {tipcomp} touching one ref step = tips)")
# merge intervals into blocks; each block = one outermost site candidate
iv.sort()
blocks, cur = [], None
for lo, hi, k, d in iv:
    if hi - lo < 2 and k != 'ref_revisit': continue  # adjacent-step structures bridge no step
    if cur and lo < cur[1]:
        cur[1] = max(cur[1], hi); cur[2] += 1
    else:
        if cur: blocks.append(cur)
        cur = [lo, hi, 1]
if cur: blocks.append(cur)
blocks.sort(key=lambda b: roff[b[1]] - roff[b[0]], reverse=True)
log(f"intervals {len(iv)}, merged blocks {len(blocks)}; largest 5 blocks (bp): " + ', '.join(f"{bp(b[0])}-{bp(b[1])} ({b[2]} intervals)" for b in blocks[:5]))
with open(f"{out}/blocks.tsv", 'w') as f:
    f.write("start_bp\tend_bp\tspan_bp\tintervals\n")
    for b in blocks: f.write(f"{bp(b[0])}\t{bp(b[1])}\t{roff[b[1]] - roff[b[0]]}\t{b[2]}\n")
with open(f"{out}/long_intervals.tsv", 'w') as f:
    f.write("start_bp\tend_bp\tspan_bp\tkind\tdetail\n")
    for lo, hi, k, d in sorted(iv, key=lambda x: roff[x[1]] - roff[x[0]], reverse=True):
        if roff[hi] - roff[lo] < 20000: break
        f.write(f"{bp(lo)}\t{bp(hi)}\t{roff[hi] - roff[lo]}\t{k}\t{d}\n")
# which paths traverse the structures of the long intervals
compnodes = collections.defaultdict(list)
for s, c in comp.items(): compnodes[c].append(s)
nodepaths = collections.defaultdict(set)
for p, st in paths.items():
    for n, _ in st: nodepaths[n].add(p)
want = {(min(int(d.split()[1][:-1]), int(d.split()[2][:-1])), max(int(d.split()[1][:-1]), int(d.split()[2][:-1]))) for lo, hi, k, d in iv if k == 'ref_edge' and roff[hi] - roff[lo] >= 20000}
edgepaths = collections.defaultdict(set)
for p, st in paths.items():
    for i in range(len(st) - 1):
        e = (min(st[i][0], st[i + 1][0]), max(st[i][0], st[i + 1][0]))
        if e in want: edgepaths[e].add(p)
# tips: node sides without edges (povu adds a back edge from each tip to one dummy root)
side = collections.Counter()
for a, ao, b, bo in edges:
    side[(a, 'R' if ao == '+' else 'L')] += 1; side[(b, 'L' if bo == '+' else 'R')] += 1
with open(f"{out}/tips.tsv", 'w') as f:
    f.write("node\tside\tnode_bp\ton_ref\tref_bp_lo\tref_bp_hi\tn_paths\tpaths\n")
    nt = 0
    for n in seglen:
        for sd in 'LR':
            if side[(n, sd)]: continue
            nt += 1
            if n in rocc: lo = hi = bp(rocc[n][0])
            elif n in comp and ctouch.get(comp[n]): lo, hi = bp(min(ctouch[comp[n]])), bp(max(ctouch[comp[n]]))
            else: lo = hi = 'NA'
            f.write(f"{n}\t{sd}\t{seglen[n]}\t{n in rocc}\t{lo}\t{hi}\t{len(nodepaths[n])}\t{','.join(sorted(nodepaths[n]))}\n")
log(f"tips (node sides without edges): {nt}, written to tips.tsv")
far = [(n, ix) for n, ix in rep.items() if roff[ix[-1]] - roff[ix[0]] > 500000]
log(f"ref nodes revisited more than 500 kb apart: {len(far)}, {sum(seglen[n] for n, _ in far)} bp; first visits bp {min(bp(ix[0]) for _, ix in far) if far else 'NA'}-{max(bp(ix[0]) for _, ix in far) if far else 'NA'}, last visits bp {min(bp(ix[-1]) for _, ix in far) if far else 'NA'}-{max(bp(ix[-1]) for _, ix in far) if far else 'NA'}")
log("ref revisits span histogram (bp): " + str(collections.Counter(min(5, len(str(roff[ix[-1]] - roff[ix[0]]))) for ix in rep.values())) + " (key = digits of span, 5 = >=10 kb)")
# which structures alone bridge the chromosome: cut model with one kind of interval left out (our model, not povu)
def nblocks(keep):
    cur, nb, big = None, 0, 0
    for lo, hi, k, d in iv:
        if not keep(lo, hi, k, d) or (hi - lo < 2 and k != 'ref_revisit'): continue
        if cur and lo < cur[1]: cur[1] = max(cur[1], hi)
        else:
            if cur: nb += 1; big = max(big, roff[cur[1]] - roff[cur[0]])
            cur = [lo, hi]
    if cur: nb += 1; big = max(big, roff[cur[1]] - roff[cur[0]])
    return nb, big
c0 = max(range(ncomp), key=lambda c: csize[c])
for nm, kp in [('all', lambda *x: True), ('no ref_revisit', lambda lo, hi, k, d: k != 'ref_revisit'), ('no offref_comp', lambda lo, hi, k, d: k != 'offref_comp'),
               ('no ref_edge', lambda lo, hi, k, d: k != 'ref_edge'), (f'no largest component {c0}', lambda lo, hi, k, d: not d.startswith(f'component {c0}:')),
               ('no structure touching first/last 30 kb', lambda lo, hi, k, d: roff[lo] > 30000 and roff[hi] < L - 30000),
               ('only spans < 100 kb', lambda lo, hi, k, d: roff[hi] - roff[lo] < 100000)]:
    nb, big = nblocks(kp); log(f"cut model, {nm}: {nb} blocks, largest {big} bp")
multi = {p: collections.Counter(n for n, _ in st if n in rep) for p, st in paths.items()}
with open(f"{out}/long_intervals_paths.tsv", 'w') as f:
    f.write("start_bp\tend_bp\tspan_bp\tkind\tn_paths\tpaths\n")
    for lo, hi, k, d in sorted(iv, key=lambda x: roff[x[1]] - roff[x[0]], reverse=True):
        if roff[hi] - roff[lo] < 20000: break
        if k == 'offref_comp':
            c = int(d.split()[1].rstrip(':')); ps = set().union(*(nodepaths[s] for s in compnodes[c]))
        elif k == 'ref_edge':
            a, b = int(d.split()[1][:-1]), int(d.split()[2][:-1]); ps = edgepaths.get((min(a, b), max(a, b)), set())
        else:
            n = int(d.split()[1]); ps = {p for p in nodepaths[n] if multi[p][n] > 1}
        f.write(f"{bp(lo)}\t{bp(hi)}\t{roff[hi] - roff[lo]}\t{k}\t{len(ps)}\t{','.join(sorted(ps))}\n")
# per-path collinearity
with open(f"{out}/paths.tsv", 'w') as f:
    f.write("path\tlength_bp\tsteps\tfirst_node\tlast_node\tshared_step_frac\tsame_strand_frac\tstrand\tref_first_bp\tref_last_bp\tref_min_bp\tref_max_bp\treaches_start_5kb\treaches_end_5kb\tbackward_jumps_10kb\tmax_backward_jump_bp\tforward_jumps_50kb\tnodes_revisited\tmax_visits\n")
    for p, st in paths.items():
        plen = sum(seglen[n] for n, _ in st)
        sh = [(n, o) for n, o in st if n in rocc]
        same = sum(1 for n, o in sh if o == rorient[n])
        fw = same >= len(sh) - same
        idx, prev = [], None
        for n, o in (sh if fw else sh[::-1]):
            occ = rocc[n]; i = occ[0] if prev is None else min(occ, key=lambda x: abs(x - prev))
            idx.append(i); prev = i
        bj = [roff[a] - roff[b] for a, b in zip(idx, idx[1:]) if roff[a] - roff[b] > 10000]
        fj = [roff[b] - roff[a] for a, b in zip(idx, idx[1:]) if roff[b] - roff[a] > 50000]
        cnt = collections.Counter(n for n, _ in st); rv = [c for c in cnt.values() if c > 1]
        mn, mx = (bp(min(idx)), roff[max(idx) + 1]) if idx else ('NA', 'NA')
        f.write(f"{p}\t{plen}\t{len(st)}\t{st[0][0]}{st[0][1]}\t{st[-1][0]}{st[-1][1]}\t{len(sh) / len(st):.4f}\t{same / max(len(sh), 1):.4f}\t{'+' if fw else '-'}\t"
                f"{bp(idx[0]) if idx else 'NA'}\t{roff[idx[-1] + 1] if idx else 'NA'}\t{mn}\t{mx}\t{idx != [] and bp(min(idx)) <= 5000}\t{idx != [] and roff[max(idx) + 1] >= L - 5000}\t"
                f"{len(bj)}\t{max(bj, default=0)}\t{len(fj)}\t{len(rv)}\t{max(rv, default=1)}\n")
log("paths.tsv written")
# the site: ALT lengths, traversal ends, carriers
with open(vcf) as f:
    for line in f:
        if line.startswith('#CHROM'): samples = line.rstrip('\n').split('\t')[9:]
        if line[0] == '#': continue
        a = line.rstrip('\n').split('\t')
        if int(a[1]) != pos0: continue
        info = dict(kv.split('=', 1) for kv in a[7].split(';') if '=' in kv)
        alle = [a[3]] + a[4].split(','); at = info['AT'].split(',')
        car = collections.defaultdict(list)
        for s, g in zip(samples, a[9:]):
            for h, x in enumerate(g.replace('|', '/').split('/')):
                if x not in ('.', '0'): car[int(x)].append(f"{s}#h{h + 1}")
        with open(f"{out}/site_alleles.tsv", 'w') as g:
            g.write("allele\tlength_bp\tat_nodes\tat_first\tat_last\tcarriers\n")
            for k, (s, t) in enumerate(zip(alle, at)):
                steps = re.findall(r'[<>]\d+', t)
                g.write(f"{k}\t{len(s)}\t{len(steps)}\t{steps[0] if steps else 'NA'}\t{steps[-1] if steps else 'NA'}\t{','.join(car.get(k, [])) if k else 'REF'}\n")
        gts = collections.Counter(a[9:]); log(f"site POS {pos0}: {len(alle) - 1} ALT, END {int(a[1]) + len(a[3]) - 1}, GT counts {dict(gts.most_common(8))}")
log("end")
