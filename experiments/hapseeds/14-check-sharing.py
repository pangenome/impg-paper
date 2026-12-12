#!/usr/bin/env python3
"""Are the S288C chrV bases that the new default shares by all 12 haplotypes homologs? Two checks.
sample: OLD_TRACK NEW_TRACK GFA PAF SPECIES SEED N WINDOW
  Bases of S288C#0#chrV with all 12 haplotypes in NEW_TRACK and fewer in OLD_TRACK (sharing_track.py); N of them drawn with
  random.Random(SEED), each the centre of a WINDOW bp run of S288C (SNP nodes split the all-12 runs into short pieces). For each run and each S. paradoxus / S. kudriavzevii haplotype:
  the segment of its path through the run's S288C nodes in GFA (contig, start-end, strand, path visits of those nodes),
  the expected position from the flanks (median offset of the single-visit shared nodes 20 kb on each side), the distance
  of the segment from it, and the identity to S288C from the PAF record(s) that built the graph (CIGAR =/X/I/D inside the run).
offchrom: PAF_OLD PAF_NEW SPECIES
  bp of S288C#0#chrV covered by alignments to each S. kudriavzevii haplotype, split by the partner chromosome (chrV or another),
  old and new, and the bp covered only through another chromosome."""
import sys, random, re, statistics, collections
REF = 'S288C#0#chrV'
hap = lambda s: '#'.join(s.split('#')[:2])
chrom = lambda c: re.sub(r'_[0-9]+$', '', c.split('#')[2])
def species(f):
    return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1] for l in open(f) if l.strip()}
def track_all12(f, L):
    a = bytearray(L)
    for l in open(f):
        if l.startswith('start'): continue
        s, e, n, _ = l.split('\t');
        if int(n) == 12: a[int(s):int(e)] = b'\x01' * (int(e) - int(s))
    return a
def runs(mask):
    out, s = [], None
    for i, v in enumerate(mask):
        if v and s is None: s = i
        if not v and s is not None: out.append((s, i)); s = None
    if s is not None: out.append((s, len(mask)))
    return out
def cigar_window(cg, rs, re_, backward, ref_is_q, ws, we):
    """Matches, mismatches and gap bp of a PAF record inside [ws, we) of the reference side. The reference walks from rs up,
    or from re_ down when it is the target of a '-' record. A gap that the reference lacks counts when it sits inside."""
    m = x = gap = 0
    r = re_ if backward else rs
    for n, op in re.findall(r'(\d+)([=XIDM])', cg):
        n = int(n)
        adv = n if op in '=XM' or (op == 'I') == ref_is_q else 0
        lo, hi = (r - adv, r) if backward else (r, r + adv)
        ov = max(0, min(hi, we) - max(lo, ws))
        if op in '=M': m += ov
        elif op == 'X': x += ov
        elif adv: gap += ov
        elif ws <= r < we: gap += n
        r = lo if backward else hi
    return m, x, gap

def sample(old_t, new_t, gfa, paf, spf, seed, n, minlen):
    sp = species(spf)
    seglen, paths = {}, {}
    for l in open(gfa):
        if l[0] == 'S':
            f = l.split('\t', 3); seglen[f[1]] = len(f[2].rstrip('\n'))
        elif l[0] == 'P':
            f = l.rstrip('\n').split('\t'); paths[f[1]] = [(st[:-1], st[-1]) for st in f[2].split(',')]
    L = sum(seglen[nd] for nd, _ in paths[REF])
    new12, old12 = track_all12(new_t, L), track_all12(old_t, L)
    alln = runs(bytes(a and not b for a, b in zip(new12, old12)))
    newonly = [i for s_, e_ in alln for i in range(s_, e_)]
    pick = [(max(0, c - minlen // 2), min(L, c + minlen // 2)) for c in sorted(random.Random(seed).sample(newonly, n))]
    print(f'# S288C#0#chrV {L} bp; all 12 new {sum(new12)} bp, old {sum(old12)} bp; new-only {len(newonly)} bp in {len(alln)} runs '
          f'({sum(1 for s_, e_ in alln if e_ - s_ >= 100)} of >= 100 bp); {n} new-only bases drawn with seed {seed}, each the centre of a {minlen} bp window')
    # node offsets on every path
    off = {}
    for p, steps in paths.items():
        pos, d = 0, collections.defaultdict(list)
        for nd, o in steps:
            d[nd].append((pos, o)); pos += seglen[nd]
        off[p] = d
    refpos = []
    pos = 0
    for nd, o in paths[REF]:
        refpos.append((pos, nd)); pos += seglen[nd]
    partners = [p for p in paths if sp.get(hap(p)) in ('Saccharomyces paradoxus', 'Saccharomyces kudriavzevii')]
    recs = collections.defaultdict(list)
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if REF not in (f[0], f[5]): continue
        cg = next(t[5:] for t in f[12:] if t.startswith('cg:Z:'))
        ref_is_q = f[0] == REF
        rs, re_ = (int(f[2]), int(f[3])) if ref_is_q else (int(f[7]), int(f[8]))
        recs[f[5] if ref_is_q else f[0]].append((rs, re_, not ref_is_q and f[4] == '-', ref_is_q, cg))
    print('run\tS288C_start\tS288C_end\tlen\tpartner\tspecies\tsegment\tstrand\tvisits\texpected_start\tdistance_bp\tsyntenic\tidentity\taligned_bp')
    for i, (s, e) in enumerate(pick, 1):
        nodes = [nd for p0, nd in refpos if p0 < e and p0 + seglen[nd] > s]
        for p in sorted(partners):
            occ = [x for nd in nodes for x in off[p].get(nd, [])]
            if not occ: continue
            visits = max(len(off[p][nd]) for nd in nodes if nd in off[p])
            st, en = min(o for o, _ in occ), max(o + seglen[nd] for nd in nodes for o, _ in off[p].get(nd, []))
            strand = collections.Counter(orient for _, orient in occ).most_common(1)[0][0]
            fl = [o[0][0] - p0 for p0, nd in refpos if (s - 20000 <= p0 < s or e <= p0 < e + 20000)
                  for o in [off[p].get(nd, [])] if len(o) == 1]
            exp = s + statistics.median(fl) if fl else None
            dist = abs(st - exp) if exp is not None else None
            # identity: PAF records of this partner path overlapping the run
            best = None
            for rs, re_, backward, ref_is_q, cg in recs.get(p, []):
                if rs < e and re_ > s:
                    mxg = cigar_window(cg, rs, re_, backward, ref_is_q, s, e)
                    if best is None or mxg[0] + mxg[1] > best[0] + best[1]: best = mxg
            ident = f'{best[0] / max(1, sum(best)):.4f}' if best else 'NA'
            synt = 'yes' if chrom(p) == 'chrV' and dist is not None and dist <= 20000 else ('no' if dist is not None else 'NA')
            print(f'{i}\t{s}\t{e}\t{e - s}\t{p}\t{sp[hap(p)].split()[1]}\t{p}:{st}-{en}\t{strand}\t{visits}\t'
                  f'{int(exp) if exp is not None else "NA"}\t{int(dist) if dist is not None else "NA"}\t{synt}\t{ident}\t{best[0] + best[1] if best else 0}')

def offchrom(paf_old, paf_new, spf):
    sp = species(spf)
    for name, paf in (('old', paf_old), ('new', paf_new)):
        cov = collections.defaultdict(lambda: collections.defaultdict(list))   # kud hap -> chrom -> intervals on S288C chrV
        for l in open(paf):
            f = l.split('\t', 9)
            if f[0] == REF: other, s, e = f[5], int(f[2]), int(f[3])
            elif f[5] == REF: other, s, e = f[0], int(f[7]), int(f[8])
            else: continue
            if sp.get(hap(other)) != 'Saccharomyces kudriavzevii': continue
            cov[hap(other)]['chrV' if chrom(other) == 'chrV' else 'other'].append((s, e))
        def union(iv):
            out = []
            for s, e in sorted(iv):
                if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
                else: out.append([s, e])
            return out
        bp = lambda iv: sum(e - s for s, e in union(iv))
        for h in sorted(cov):
            v, o = cov[h]['chrV'], cov[h]['other']
            only_other = bp(v + o) - bp(v)
            print(f'{name}\t{h}\tS288C_chrV_bp_via_chrV={bp(v)}\tvia_other_chromosomes={bp(o)}\tonly_via_other={only_other}\tany={bp(v + o)}')

if __name__ == '__main__':
    if sys.argv[1] == 'sample': sample(*sys.argv[2:7], int(sys.argv[7]), int(sys.argv[8]), int(sys.argv[9]))
    elif sys.argv[1] == 'offchrom': offchrom(*sys.argv[2:5])
    else: sys.exit(__doc__)
