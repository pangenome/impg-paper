#!/usr/bin/env python3
"""Label the reverse-strand FastGA records of pafclass.py against the SyRI truth set (invtruth.py collect) and tabulate rescue rules.
Labels: inv = a SyRI INV of the same sequence pair with reciprocal overlap >= 0.5 on both sequences; in_inv = >= 0.5 of the record
inside a SyRI INV on both sequences (a piece of a longer inversion); invtr = the same with INVTR or INVDP (inverted translocation or
duplication); none = no such call. Sets: rescued (plane 0, final 1), farinv (class inv_off, final 1, kept by the plane sweep).
dev_flank: distance of the record centre from the diagonal of the closer of the two chain pieces that flank it on the query (pafclass.py
dev uses the piece with the nearest centre only, so an indel of a few kb between the two pieces moves it). Grid rules: nearest
(dev <= D and qlen >= L), flank (dev_flank <= D and qlen >= L).
Usage: invlabel.py records.tsv truth.tsv OUTPREFIX   -> OUTPREFIX.records.tsv, .bins.tsv, .grid.tsv"""
import sys, collections, bisect
rec_f, truth_f, out = sys.argv[1:4]
T = collections.defaultdict(list)
for i, l in enumerate(open(truth_f)):
    a = l.rstrip('\n').split('\t')
    if i == 0: continue
    s = (a[0], a[1], int(a[3]), int(a[4]), int(a[6]), int(a[7]))
    T[(a[2], a[5])].append(s); T[(a[5], a[2])].append((a[0], a[1], s[4], s[5], s[2], s[3]))
def ov(a0, a1, b0, b1): return max(0, min(a1, b1) - max(a0, b0))
def label(q, qs, qe, t, ts, te):
    best = ('none', '', 0.0)
    for cid, ty, a0, a1, b0, b1 in T.get((q, t), []):
        oq, ot = ov(qs, qe, a0, a1), ov(ts, te, b0, b1)
        if not oq or not ot: continue
        recip = min(oq / (qe - qs), oq / (a1 - a0), ot / (te - ts), ot / (b1 - b0)); inside = min(oq / (qe - qs), ot / (te - ts))
        lab = ('inv' if recip >= 0.5 else 'in_inv' if inside >= 0.5 else None) if ty == 'INV' else ('invtr' if inside >= 0.5 else None)
        rank = {'inv': 3, 'in_inv': 2, 'invtr': 1}
        if lab and (best[0] == 'none' or rank[lab] > rank[best[0]]): best = (lab, cid, recip)
    return best
ch = collections.defaultdict(list)  # chain pieces per ordered pair: (query centre, diagonal, strand)
for i, l in enumerate(open(rec_f)):
    a = l.split('\t')
    if i == 0 or a[9] != 'chain': continue
    qs, qe, ts, te = int(a[1]), int(a[2]), int(a[4]), int(a[5])
    ch[(a[0], a[3])].append(((qs + qe) / 2, (ts + te) / 2 - (qs + qe) / 2 if a[6] == '+' else (ts + te) / 2 + (qs + qe) / 2, a[6]))
for k in ch: ch[k].sort()
def flank(q, qs, qe, t, ts, te):
    c = ch[(q, t)]; qm, tm = (qs + qe) / 2, (ts + te) / 2; j = bisect.bisect_left([x[0] for x in c], qm)
    return int(min(abs(tm - (qm + d)) if s == '+' else abs(tm - (d - qm)) for x in (j - 1, j) if 0 <= x < len(c) for _, d, s in [c[x]]))
rows = []
with open(out + '.records.tsv', 'w') as o:
    for i, l in enumerate(open(rec_f)):
        a = l.rstrip('\n').split('\t')
        if i == 0: o.write(l.rstrip('\n') + '\tset\tlabel\ttruth_id\treciprocal\tdev_flank\n'); continue
        if a[6] != '-' or a[17] != '1': continue
        st = 'rescued' if a[16] == '0' else 'farinv' if a[9] == 'inv_off' else None
        if not st: continue
        lab, cid, rc = label(a[0], int(a[1]), int(a[2]), a[3], int(a[4]), int(a[5])); df = flank(a[0], int(a[1]), int(a[2]), a[3], int(a[4]), int(a[5]))
        rows.append((st, int(a[12]), int(a[7]), lab, df)); o.write(l.rstrip('\n') + f'\t{st}\t{lab}\t{cid}\t{rc:.3f}\t{df}\n')
DB = [(1000, '<=1k'), (2000, '1-2k'), (5000, '2-5k'), (10000, '5-10k'), (50000, '10-50k'), (10**12, '>50k')]
LB = [(200, '<200'), (500, '200-500'), (1000, '500-1k'), (2000, '1-2k'), (10**12, '>=2k')]
def b(v, B): return next(n for x, n in B if (v <= x if B is DB else v < x))
labs = ['inv', 'in_inv', 'invtr', 'none']
with open(out + '.bins.tsv', 'w') as o:
    o.write('set\tdev_bin\tqlen_bin\trecords\t' + '\t'.join(labs) + '\n')
    for st in ('rescued', 'farinv'):
        c = collections.Counter((b(d, DB), b(q, LB), lab) for s, d, q, lab, _ in rows if s == st)
        for _, dn in DB:
            for _, ln in LB:
                n = [c[(dn, ln, x)] for x in labs]
                if sum(n): o.write(f'{st}\t{dn}\t{ln}\t{sum(n)}\t' + '\t'.join(map(str, n)) + '\n')
        n = collections.Counter(lab for s, d, q, lab, _ in rows if s == st)
        o.write(f'{st}\tall\tall\t{sum(n.values())}\t' + '\t'.join(str(n[x]) for x in labs) + '\n')
with open(out + '.grid.tsv', 'w') as o:
    o.write('rule\tD\tL\tkept\t' + '\t'.join(f'{x}_kept\t{x}_total' for x in labs) + '\n')
    R = [r for r in rows if r[0] == 'rescued']
    for rule, col in (('nearest', 1), ('flank', 4)):
      for D in (1000, 2000, 5000, 10000, 10**12):
        for L in (0, 200, 500, 1000, 2000):
            k = [r for r in R if r[col] <= D and r[2] >= L]
            o.write(f"{rule}\t{D if D < 10**12 else 'inf'}\t{L}\t{len(k)}\t" + '\t'.join(f'{sum(r[3] == x for r in k)}\t{sum(r[3] == x for r in R)}' for x in labs) + '\n')
print(f'invlabel: {len(rows)} records labelled, ' + ', '.join(f'{st} {lab} {n}' for (st, lab), n in sorted(collections.Counter((r[0], r[3]) for r in rows).items())), file=sys.stderr)
