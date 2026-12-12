#!/usr/bin/env python3
"""Before (impg main) against after (PR) on the yeast12 partitions.
Usage: 03-compare.py PARTITIONS.bed BEFORE_DIR AFTER_DIR OUT_PREFIX
1. Re-implements both partition readers on PARTITIONS.bed (no -d, so only touching rows merge) and counts rows used and
   dropped, by the haplotype of the partition's first row; checks the windows against the calls files of both runs.
2. Checks that the rows of partitions whose first row is not S288C#0 overlap no row of any other partition.
3. Per sample: windows and bp attempted (calls), called (mosaic), scored, and score A on all windows, on the windows of
   both runs and on the new windows only. Writes OUT_PREFIX.samples.tsv and OUT_PREFIX.reader.tsv."""
import collections, sys, time
bed, before, after, out = sys.argv[1:5]
SAMPLES = 'sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30'.split()
def log(m): print(f"[{time.strftime('%F %T %Z')}] compare: {m}", file=sys.stderr, flush=True)
hap = lambda c: '#'.join(c.split('#')[:2]) if c.count('#') == 2 else c
log(f'partitions {bed}, before {before}, after {after}')
parts = collections.OrderedDict()
for l in open(bed):
    c, s, e, p = l.rstrip('\n').split('\t')[:4]
    parts.setdefault(p, []).append((c, int(s), int(e)))
def merge(rows):
    blocks = []
    for c, s, e in sorted(rows):
        if blocks and blocks[-1][0] == c and s <= blocks[-1][2]: blocks[-1][2] = max(blocks[-1][2], e)
        else: blocks.append([c, s, e])
    return [tuple(b) for b in blocks]
win = {'old': set(), 'new': set()}
rd = collections.Counter()
for p, rows in parts.items():
    first, ref = rows[0][0], hap(rows[0][0])
    old = [r for r in rows if r[0] == first]; new = [r for r in rows if hap(r[0]) == ref]
    win['old'] |= set(merge(old)); win['new'] |= set(merge(new))
    k = 'S288C#0' if ref == 'S288C#0' else 'other'
    rd[k, 'partitions'] += 1; rd[k, 'rows'] += len(rows)
    rd[k, 'old_used'] += len(old); rd[k, 'new_used'] += len(new)
    rd[k, 'same_hap_other_seq'] += len(new) - len(old); rd[k, 'other_hap'] += len(rows) - len(new)
    rd[k, 'old_windows'] += len(merge(old)); rd[k, 'new_windows'] += len(merge(new))
with open(f'{out}.reader.tsv', 'w') as o:
    keys = ['partitions', 'rows', 'old_used', 'new_used', 'same_hap_other_seq', 'other_hap', 'old_windows', 'new_windows']
    o.write('first_row_haplotype\t' + '\t'.join(keys) + '\n')
    for k in ('S288C#0', 'other'):
        o.write(k + '\t' + '\t'.join(str(rd[k, x]) for x in keys) + '\n')
        log(f'reader, partitions with first row on {k}: ' + ', '.join(f'{x} {rd[k, x]}' for x in keys))
# 2. rows of non-S288C-first partitions against rows of every other partition
by_seq = collections.defaultdict(list)
for p, rows in parts.items():
    for c, s, e in rows: by_seq[c].append((s, e, p))
ov = 0
for p, rows in parts.items():
    if hap(rows[0][0]) == 'S288C#0': continue
    for c, s, e in rows:
        hits = [q for (s2, e2, q) in by_seq[c] if q != p and min(e, e2) > max(s, s2)]
        ov += len(hits)
        if hits: log(f'partition {p} row {c}:{s}-{e} overlaps partitions {hits}')
log(f'rows of partitions with a non-S288C#0 first row that overlap a row of another partition: {ov}')
# windows overlapping each other after the fix
ws = sorted(win['new']); n_ov = sum(1 for a, b in zip(ws, ws[1:]) if a[0] == b[0] and b[1] < a[2])
log(f'reader windows: old {len(win["old"])}, new {len(win["new"])}, old subset of new {win["old"] <= win["new"]}, overlapping new windows {n_ov}')
def uni(ws, pred):
    by = collections.defaultdict(list)
    for c, s, e in ws:
        if pred(c): by[c].append((s, e))
    t = 0
    for iv in by.values():
        ce = -1
        for s, e in sorted(iv):
            if s >= ce: t += e - s; ce = e
            elif e > ce: t += e - ce; ce = e
    return t
nuc = lambda c: c.startswith('S288C#0#') and not c.endswith('chrMT')
parts_nuc = uni([r for rows in parts.values() for r in rows], nuc)
log(f'S288C#0 nuclear bp in partitions {parts_nuc}, in old windows {uni(win["old"], nuc)}, in new windows {uni(win["new"], nuc)}')
def calls(d, s):
    return {(f[2], int(f[3]), int(f[4])) for f in (l.split('\t') for l in open(f'{d}/{s}.calls.tsv') if not l.startswith('#'))}
def windows(d):
    r = collections.defaultdict(dict)
    for l in open(f'{d}/score/windows.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'sample': continue
        c, se = f[2].rsplit(':', 1); s, e = map(int, se.split('-'))
        r[f[0]][(c, s, e)] = (int(f[3]), f[4], f[5], f[6])
    return r
SC = ('both_correct', 'one_correct', 'none_correct', 'not_two_phases')
def score(wd, keys):
    sbp = sum(wd[k][0] for k in keys if wd[k][1] in SC); ok = sum(wd[k][0] for k in keys if wd[k][1] == 'both_correct')
    n = collections.Counter(wd[k][1] for k in keys)
    return sbp, ok, (f'{ok / sbp:.4f}' if sbp else 'NA'), n
wb, wa = windows(before), windows(after)
cols = ['sample', 'calls_before', 'calls_after', 'attempted_bp_before', 'attempted_bp_after', 'attempted_S288C_nuclear_bp_before', 'attempted_S288C_nuclear_bp_after',
        'scored_bp_before', 'scored_bp_after', 'A_before', 'A_after', 'old_windows_A_before', 'old_windows_A_after', 'old_windows_status_changed', 'old_windows_lost',
        'new_windows_called', 'new_windows_scored_bp', 'new_windows_A', 'new_windows_status']
with open(f'{out}.samples.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for s in SAMPLES:
        cb, ca = calls(before, s), calls(after, s)
        if cb != win['old'] or ca != win['new']:
            raise SystemExit(f'{s}: call windows differ from the re-implemented readers (before {len(cb)} vs {len(win["old"])}, after {len(ca)} vs {len(win["new"])})')
        b, a = wb[s], wa[s]
        old_keys = [k for k in a if k in b]; new_keys = [k for k in a if k not in win['old']]
        missing = [k for k in b if k not in a]
        if missing: log(f'{s}: {len(missing)} windows in the mosaic before and not after: {missing}')
        changed = sum(1 for k in old_keys if a[k][1:] != b[k][1:])
        sb, sa = score(b, list(b)), score(a, list(a))
        ob, oa = score(b, old_keys), score(a, old_keys)
        nw = score(a, new_keys)
        row = [s, len(cb), len(ca), uni(cb, lambda c: True), uni(ca, lambda c: True), uni(cb, nuc), uni(ca, nuc), sb[0], sa[0], sb[2], sa[2], ob[2], oa[2], changed, len(missing),
               len(new_keys), nw[0], nw[2], ';'.join(f'{k}={v}' for k, v in sorted(nw[3].items()))]
        o.write('\t'.join(map(str, row)) + '\n')
        log(' '.join(f'{c}={v}' for c, v in zip(cols, row)))
log('done')
