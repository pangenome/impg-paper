#!/usr/bin/env python3
# Check PAF records against the sequences and count overlapping pieces. Per record: CIGAR query and target lengths equal the coordinates,
# every '=' base matches and every 'X' base differs (query reverse-complemented on '-'). Per (query, target, strand): records, and the
# consecutive colinear pieces (the second starts and ends after the first on both sequences, overlap at most 1 kb) whose query or target intervals overlap (overlapping breaks, as 50-paf-pieces.py) with the bp aligned twice on the query.
# Usage: 61-paf-validate.py FASTA PAF LABEL   (prints one TSV row: label, records, pairs with 2+ records, overlapping breaks, query bp aligned twice, bad records by reason)
import sys, re, collections, time
fa, p, lab = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 61-paf-validate: {m}", file=sys.stderr, flush=True)
seq, name = {}, None
for l in open(fa):
    if l.startswith('>'): name = l[1:].split()[0]; seq[name] = []
    else: seq[name].append(l.strip().upper())
seq = {k: ''.join(v) for k, v in seq.items()}
RC = str.maketrans('ACGTN', 'TGCAN')
bad = collections.Counter(); grp = collections.defaultdict(list); n = 0
for l in open(p):
    f = l.rstrip('\n').split('\t'); n += 1
    q, ql, qs, qe, st, t, tl, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8])
    grp[q, t, st].append((qs, qe, ts, te))
    cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
    if cg is None: bad['no_cigar'] += 1; continue
    if len(seq[q]) != ql or len(seq[t]) != tl: bad['length_column'] += 1; continue
    ops = [(int(k), o) for k, o in re.findall(r'(\d+)([MIDX=])', cg)]
    if ''.join(f'{k}{o}' for k, o in ops) != cg: bad['cigar_syntax'] += 1; continue
    if sum(k for k, o in ops if o in 'MI=X') != qe - qs: bad['query_length'] += 1; continue
    if sum(k for k, o in ops if o in 'MD=X') != te - ts: bad['target_length'] += 1; continue
    Q = seq[q][qs:qe] if st == '+' else seq[q][qs:qe].translate(RC)[::-1]; T = seq[t][ts:te]; i = j = 0; mm = 0
    for k, o in ops:
        if o == '=': mm += sum(a != b for a, b in zip(Q[i:i + k], T[j:j + k]))
        if o == 'X': mm += sum(a == b for a, b in zip(Q[i:i + k], T[j:j + k]))
        i += k if o in 'MI=X' else 0; j += k if o in 'MD=X' else 0
    if mm: bad['base_mismatch'] += 1
multi = sum(len(v) > 1 for v in grp.values()); brk = twice = 0
for (q, t, st), v in grp.items():
    v.sort()
    for a, b in zip(v, v[1:]):
        dq = b[0] - a[1]; dt = (b[2] - a[3]) if st == '+' else (a[2] - b[3])
        colin = b[0] > a[0] and b[1] > a[1] and ((b[2] > a[2] and b[3] > a[3]) if st == '+' else (b[3] < a[3] and b[2] < a[2]))
        if not colin or dq < -1000 or dt < -1000: continue   # repeat hit (contained or out of order), not a break of one alignment
        if dq < 0 or dt < 0: brk += 1; twice += max(0, -dq)
log(f'{lab}: {n} records, {len(grp)} (query, target, strand) groups, {multi} with 2+ records, {brk} overlapping breaks, {twice} query bp aligned twice, bad records {dict(bad) or 0}')
print(f"{lab}\t{n}\t{len(grp)}\t{multi}\t{brk}\t{twice}\t{sum(bad.values())}\t{','.join(f'{k}:{v}' for k, v in sorted(bad.items())) or '.'}")
