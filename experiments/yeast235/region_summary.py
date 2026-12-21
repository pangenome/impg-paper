#!/usr/bin/env python3
"""Summarize 05-region.sh outputs. Usage: region_summary.py REGION_DIR SPECIES.tsv REF_HAP

Reads REGION_DIR/inputs.tsv (label, file, index), candidates.bed, copies.tsv, cup1.30mer.tsv, tiles.bed and, per input
label, LABEL/NAME.{d0.bed,bed,x.bed,gfa,vcf} (+ d0.paf, refine.tsv, refine.support.bed, pca.tsv for alignment inputs)
and LABEL/tiles.x.m{1,2,3}.bed. Writes into REGION_DIR:
  haplotypes.tsv  input x candidate x haplotype: intervals and bp at -d 0, -d (40k alignments, 10k SYNG), -x; PAF identity; gene copies inside
                  the -d intervals (a copy counts when half of it overlaps; N90/N80 = identity to R64 >= 0.90/0.80);
                  copies genome-wide; refine support; PC1, PC2; most visits of one haplotype to a GFA segment
  regions.tsv     input x candidate: refine before/after, GFA segments/bp/links/paths, VCF records by type
  recall.tsv      input x transitive depth: tile bp per (tile, target haplotype) union, recall against a baseline
                  (wfmash none with the same format for wfmash sparse sets, FastGA none PAF otherwise), extra bp
  formats.tsv     aligner/strategy x output: PAF vs 1ALN vs TPA, rows identical and differing (sorted BED rows)
Haplotypes and their order come from SPECIES.tsv (haplotype, species)."""
import collections, os, sys, time

def log(m):
    print(f"[{time.strftime('%F %T %Z')}] region_summary: {m}", file=sys.stderr, flush=True)

GENES = {'CUP1': ['CUP1-1'], 'ENA': ['ENA1'], 'ASP3': ['ASP3-1'], 'MAL1': ['MAL11', 'MAL12', 'MAL13'], 'ACT1': ['ACT1']}
hap = lambda s: '#'.join(s.split('#')[:2])
R, species_tsv, ref = sys.argv[1:4]
SPECIES = dict(l.rstrip('\n').split('\t') for l in open(species_tsv) if l.strip())
inputs = [l.rstrip('\n').split('\t') for l in open(f'{R}/inputs.tsv')]
cands = [l.rstrip('\n').split('\t') for l in open(f'{R}/candidates.bed')]
log(f'{len(inputs)} inputs, {len(cands)} candidates, {len(SPECIES)} haplotypes, reference {ref}')

def bed(path):
    return [(f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else '') for f in (l.rstrip('\n').split('\t') for l in open(path)) if f[0]]

copies = collections.defaultdict(list)
with open(f'{R}/copies.tsv') as fh:
    next(fh)
    for line in fh:
        g, length, ctg, strand, end, ed, ident = line.rstrip('\n').split('\t')
        copies[g].append((ctg, int(end) - int(length), int(end), float(ident)))

def fmt(g, cs):
    n90, n80 = sum(c[3] >= 0.90 for c in cs), sum(c[3] >= 0.80 for c in cs)
    return f"{g}:{n90}/{n80}" + (f"({min(c[3] for c in cs):.3f}-{max(c[3] for c in cs):.3f})" if cs else '')

def gfa_stats(path):
    s = l = p = bp = 0
    depth = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S': s += 1; bp += len(f[2])
        elif f[0] == 'L': l += 1
        elif f[0] == 'P':
            p += 1
            c = collections.Counter(st[:-1] for st in f[2].split(','))
            depth[hap(f[1])] = max(depth.get(hap(f[1]), 0), max(c.values()))
    return s, bp, l, p, depth

def vcf_types(path):  # NA when impg gfa2vcf exited 1 and wrote no VCF (05-region.sh logs and counts that failure)
    if not os.path.exists(path): return collections.defaultdict(lambda: 'NA')
    n = collections.Counter()
    for line in open(path):
        if line.startswith('#'): continue
        f = line.split('\t')
        for alt in f[4].split(','):
            n['snv' if len(f[3]) == len(alt) == 1 else 'indel' if (len(f[3]) == 1 or len(alt) == 1) else 'other'] += 1
    return n

hrows, rrows = [], []
for label, _, _ in inputs:
    O = f'{R}/{label}'
    for ctg, a, b, name, gs, ge in cands:
        p = f'{O}/{name}'
        d0, m10, x = bed(f'{p}.d0.bed'), bed(f'{p}.bed'), bed(f'{p}.x.bed')
        aln = label != 'syng'
        ident, support, pcs, refrow = collections.defaultdict(lambda: [0, 0]), set(), collections.defaultdict(dict), ['NA'] * 8
        if aln:
            for line in open(f'{p}.d0.paf'):
                f = line.split('\t'); ident[hap(f[0])][0] += int(f[9]); ident[hap(f[0])][1] += int(f[10])
            rr = [l.rstrip('\n').split('\t') for l in open(f'{p}.refine.tsv') if not l.startswith('#')]
            if len(rr) != 1: sys.exit(f'{label} {name}: expected 1 refine row, got {len(rr)}')
            refrow = rr[0]
            support = {hap(r[0]) for r in bed(f'{p}.refine.support.bed')}
            with open(f'{p}.pca.tsv') as fh:
                next(fh)
                for line in fh:
                    f = line.rstrip('\n').split('\t'); pcs[f[3]][int(f[4])] = f[5]
        s, sbp, l, np_, depth = gfa_stats(f'{p}.gfa')
        vt = vcf_types(f'{p}.vcf')
        rrows.append([label, name, f'{ctg}:{a}-{b}', int(b) - int(a), f'{ctg}:{gs}-{ge}'] +
                     ([refrow[4], refrow[5], refrow[6], refrow[7], len(support)] if aln else ['NA'] * 5) +
                     [s, sbp, l, np_, vt['snv'], vt['indel'], vt['other']])
        for h, sp in SPECIES.items():
            sel = lambda rows: [r for r in rows if hap(r[0]) == h]
            m = sel(m10)
            cin, call = [], []
            for g in GENES[name]:
                allc = [c for c in copies[g] if hap(c[0]) == h]
                cin.append(fmt(g, [c for c in allc if any(c[0] == r[0] and min(c[2], r[2]) - max(c[1], r[1]) >= (c[2] - c[1]) / 2 for r in m)]))
                call.append(fmt(g, allc))
            idn = ident.get(h)
            hrows.append([label, name, h, sp, len(sel(d0)), sum(r[2] - r[1] for r in sel(d0)), len(m), sum(r[2] - r[1] for r in m),
                          ';'.join(f'{r[0]}:{r[1]}-{r[2]}' for r in m) or 'none', len(sel(x)), sum(r[2] - r[1] for r in sel(x)),
                          f'{idn[0] / idn[1]:.4f}' if idn else 'NA', ','.join(cin), ','.join(call),
                          ('yes' if h in support else 'no') if aln else 'NA', pcs.get(h, {}).get(1, 'NA'), pcs.get(h, {}).get(2, 'NA'), depth.get(h, 0)])
    log(f'{label}: done')
with open(f'{R}/haplotypes.tsv', 'w') as o:
    o.write('input\tcandidate\thaplotype\tspecies\td0_intervals\td0_bp\td10k_intervals\td10k_bp\td10k_intervals_list\tx_intervals\tx_bp\t'
            'd0_paf_identity\tcopies_in_impg_interval(N90/N80,identity_range)\tcopies_genome_wide(N90/N80,identity_range)\trefine_spans_both_ends\tPC1\tPC2\tgfa_max_segment_visits\n')
    for r in hrows: o.write('\t'.join(map(str, r)) + '\n')
with open(f'{R}/regions.tsv', 'w') as o:
    o.write('input\tcandidate\tregion\tregion_bp\tgene_span\trefine_support_before\trefine_support_after\trefine_left_ext_bp\trefine_right_ext_bp\t'
            'refine_support_haplotypes\tgfa_S\tgfa_bp\tgfa_L\tgfa_P\tvcf_snv\tvcf_indel\tvcf_other\n')
    for r in rrows: o.write('\t'.join(map(str, r)) + '\n')

# recall of tiles: union per (tile, target haplotype), self haplotype excluded
def tile_sets(path):
    d = collections.defaultdict(list)
    for c, s, e, q in bed(path):
        if hap(c) != ref: d[(q, c)].append((s, e))
    out = {}
    for k, iv in d.items():
        iv.sort(); m = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[k] = m
    return out
def size(sets): return sum(e - s for iv in sets.values() for s, e in iv)
def inter(a, b):
    t = 0
    for k, iv in a.items():
        for s, e in iv:
            for s2, e2 in b.get(k, []): t += max(0, min(e, e2) - max(s, s2))
    return t
labels = [i[0] for i in inputs]
with open(f'{R}/recall.tsv', 'w') as o:
    o.write('input\tmax_depth\tbaseline\tbp\tbaseline_bp\tshared_bp\trecall\textra_bp\n')
    for m in (1, 2, 3):
        sets = {l: tile_sets(f'{R}/{l}/tiles.x.m{m}.bed') for l in labels}
        for l in labels:
            al, fm = l.split('.')[0], l.rsplit('.', 1)[-1]  # labels ALIGNER.SPARSIFY.FORMAT, SPARSIFY may hold a dot (giant_0.99)
            base = f'wfmash.none.{fm}' if al == 'wfmash' and not l.startswith('wfmash.none.') else 'fastga.none.paf'
            bset = sets[base]
            if l == 'syng':  # SYNG indexes only the S. cerevisiae haplotypes: compare it with the baseline on those
                bset = {k: v for k, v in bset.items() if SPECIES.get(hap(k[1])) == 'Saccharomyces cerevisiae'}
            sh, bs, ls = inter(sets[l], bset), size(bset), size(sets[l])
            o.write(f'{l}\t{m}\t{base}\t{ls}\t{bs}\t{sh}\t{sh / bs:.4f}\t{ls - sh}\n')
with open(f'{R}/formats.tsv', 'w') as o:
    o.write('aligner_strategy\toutput\tpaf_rows\t1aln_rows\ttpa_rows\tpaf_eq_1aln\tpaf_eq_tpa\trows_only_paf_vs_tpa\trows_only_tpa_vs_paf\n')
    sets = sorted({l.rsplit('.', 1)[0] for l in labels if l != 'syng'})
    outs = [f'{c[3]}.d0.bed' for c in cands] + [f'{c[3]}.x.bed' for c in cands] + [f'tiles.x.m{m}.bed' for m in (1, 2, 3)]
    for s in sets:
        for out in outs:
            rows = {f: sorted(open(f'{R}/{s}.{f}/{out}').read().splitlines()) for f in ('paf', '1aln', 'tpa')}
            sp, st = set(rows['paf']), set(rows['tpa'])
            o.write(f"{s}\t{out}\t{len(rows['paf'])}\t{len(rows['1aln'])}\t{len(rows['tpa'])}\t{rows['paf'] == rows['1aln']}\t{rows['paf'] == rows['tpa']}\t{len(sp - st)}\t{len(st - sp)}\n")
log('done: haplotypes.tsv, regions.tsv, recall.tsv, formats.tsv')
