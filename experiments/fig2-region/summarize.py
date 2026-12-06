#!/usr/bin/env python3
"""Summarize the impg screen per candidate region and haplotype.

Usage: summarize.py SCREEN_DIR COPIES.tsv SPECIES.tsv OUT_PREFIX

SPECIES.tsv: haplotype (SAMPLE#HAP) and species, one per line; it sets the haplotypes and their order.

Reads, for every row of SCREEN_DIR/candidates.bed (contig, start, end, name, gene span start, gene span end):
  NAME.d0.bed  (impg query -d 0), NAME.d0.paf (impg query -d 0 -o paf), NAME.bed (impg query -d 10k),
  NAME.x.bed (impg query -d 10k -x), NAME.refine.tsv, NAME.refine.support.bed, NAME.similarity.tsv,
  NAME.pca.tsv, NAME.gfa, and impg-version.tsv (the impg commit, written into the regions table).
Writes OUT_PREFIX.haplotypes.tsv (one row per candidate and haplotype), OUT_PREFIX.regions.tsv (one row per
candidate), OUT_PREFIX.similarity.tsv (estimated identity and jaccard matrices in long form).
Copies of a gene count inside an impg interval when at least half of the copy overlaps the interval.
Copies are reported as N90/N80 (identity >= 0.90 / >= 0.80 to the SGD R64 gene) with the identity range.
"""
import sys, time, collections

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

GENES = {'CUP1': ['CUP1-1'], 'ENA': ['ENA1'], 'ASP3': ['ASP3-1'], 'MAL1': ['MAL11', 'MAL12', 'MAL13'],
         'MAL3': ['MAL31', 'MAL32', 'MAL33'], 'ARR': ['ARR1', 'ARR2', 'ARR3'], 'FLO1': ['FLO1']}
hap = lambda s: '#'.join(s.split('#')[:2])

screen, copies_tsv, species_tsv, out = sys.argv[1:5]
log(f"inputs screen={screen} copies={copies_tsv} species={species_tsv} out={out}")
with open(species_tsv) as fh:
    SPECIES = dict(l.rstrip('\n').split('\t') for l in fh if l.strip())
HAPS = list(SPECIES)
log(f"{len(HAPS)} haplotypes: {SPECIES}")

def fmt_copies(g, cs):
    n90, n80 = sum(c[3] >= 0.90 for c in cs), sum(c[3] >= 0.80 for c in cs)
    rng = f"({min(c[3] for c in cs):.3f}-{max(c[3] for c in cs):.3f})" if cs else ''
    return f"{g}:{n90}/{n80}{rng}"

copies = collections.defaultdict(list)  # gene -> [(contig, start, end, identity)]
with open(copies_tsv) as fh:
    next(fh)
    for line in fh:
        g, length, ctg, strand, end, ed, ident = line.rstrip('\n').split('\t')
        copies[g].append((ctg, int(end) - int(length), int(end), float(ident)))

def read_bed(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            rows.append((f[0], int(f[1]), int(f[2])))
    return rows

def gfa_stats(path):
    s = l = p = bp = 0
    seglen, depth = {}, {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if f[0] == 'S':
                s += 1; bp += len(f[2]); seglen[f[1]] = len(f[2])
            elif f[0] == 'L':
                l += 1
            elif f[0] == 'P':
                p += 1
                c = collections.Counter(st[:-1] for st in f[2].split(','))
                h = hap(f[1])
                depth[h] = max(depth.get(h, 0), max(c.values()))
    return s, bp, l, p, depth

with open(f"{screen}/impg-version.tsv") as fh:
    commit = dict(l.rstrip('\n').split('\t', 1) for l in fh)['impg_commit']
log(f"impg commit {commit}")
hrows, rrows, srows = [], [], []
with open(f"{screen}/candidates.bed") as fh:
    cands = [l.rstrip('\n').split('\t') for l in fh]
for ctg, a, b, name, gs, ge in cands:
    region = f"{ctg}:{a}-{b}"
    d0, merged, trans = (read_bed(f"{screen}/{name}{s}.bed") for s in ('.d0', '', '.x'))
    ident = collections.defaultdict(lambda: [0, 0])
    with open(f"{screen}/{name}.d0.paf") as fh:
        for line in fh:
            f = line.split('\t')
            ident[hap(f[0])][0] += int(f[9]); ident[hap(f[0])][1] += int(f[10])
    with open(f"{screen}/{name}.refine.tsv") as fh:
        ref = [l.rstrip('\n').split('\t') for l in fh if not l.startswith('#')]
    if len(ref) != 1:
        sys.exit(f"{name}: expected 1 refine row, got {len(ref)}")
    ref = ref[0]
    support = {hap(r[0]) for r in read_bed(f"{screen}/{name}.refine.support.bed")}
    pcs = collections.defaultdict(dict)
    with open(f"{screen}/{name}.pca.tsv") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip('\n').split('\t')
            pcs[f[3]][int(f[4])] = float(f[5])
    with open(f"{screen}/{name}.similarity.tsv") as fh:
        hdr = next(fh).rstrip('\n').split('\t')
        for line in fh:
            d = dict(zip(hdr, line.rstrip('\n').split('\t')))
            srows.append((name, d['group.a'], d['group.b'], d['group.a.length'], d['group.b.length'],
                          d['jaccard.similarity'], d['estimated.identity']))
    gs_, gbp, gl, gp, gdepth = gfa_stats(f"{screen}/{name}.gfa")
    rrows.append((commit[:7], name, region, int(b) - int(a), f"{ctg}:{gs}-{ge}", ref[4], ref[5], ref[6], ref[7],
                  len(support), ','.join(sorted(support)), gs_, gbp, gl, gp))
    for h in HAPS:
        sel = lambda rows: [r for r in rows if hap(r[0]) == h]
        m = sel(merged)
        cp_in, cp_all = [], []
        for g in GENES[name]:
            allc = [c for c in copies[g] if hap(c[0]) == h]
            inc = [c for c in allc if any(c[0] == r[0] and min(c[2], r[2]) - max(c[1], r[1]) >= (c[2] - c[1]) / 2 for r in m)]
            cp_in.append(fmt_copies(g, inc))
            cp_all.append(fmt_copies(g, allc))
        idn = ident.get(h)
        hrows.append((name, h, SPECIES[h], len(sel(d0)), sum(r[2] - r[1] for r in sel(d0)), len(m), sum(r[2] - r[1] for r in m),
                      ';'.join(f"{r[0]}:{r[1]}-{r[2]}" for r in m) or 'none', len(sel(trans)), sum(r[2] - r[1] for r in sel(trans)),
                      f"{idn[0] / idn[1]:.4f}" if idn else 'NA', ','.join(cp_in), ','.join(cp_all),
                      'yes' if h in support else 'no', pcs.get(h, {}).get(1, 'NA'), pcs.get(h, {}).get(2, 'NA'), gdepth.get(h, 0)))
    log(f"{name}: {len(m)} rows")

with open(f"{out}.haplotypes.tsv", 'w') as o:
    o.write('candidate\thaplotype\tspecies\td0_intervals\td0_bp\td10k_intervals\td10k_bp\td10k_intervals_list\tx_intervals\tx_bp\t'
            'd0_paf_identity\tcopies_in_impg_interval(N90/N80,identity_range)\tcopies_genome_wide(N90/N80,identity_range)\trefine_spans_both_ends\tPC1\tPC2\tgfa_max_node_visits\n')
    for r in hrows:
        o.write('\t'.join(map(str, r)) + '\n')
with open(f"{out}.regions.tsv", 'w') as o:
    o.write('impg_commit\tcandidate\tregion\tregion_bp\tgene_span\trefine_support_before\trefine_support_after\trefine_left_ext_bp\t'
            'refine_right_ext_bp\trefine_support_haplotypes\trefine_haplotypes\tgfa_S\tgfa_bp\tgfa_L\tgfa_P\n')
    for r in rrows:
        o.write('\t'.join(map(str, r)) + '\n')
with open(f"{out}.similarity.tsv", 'w') as o:
    o.write('candidate\tgroup.a\tgroup.b\tgroup.a.length\tgroup.b.length\tjaccard.similarity\testimated.identity\n')
    for r in srows:
        o.write('\t'.join(map(str, r)) + '\n')
log("done")
