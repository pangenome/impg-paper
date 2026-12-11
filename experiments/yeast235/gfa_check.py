#!/usr/bin/env python3
"""Check that every path of a GFA spells its input sequence. Usage: gfa_check.py GRAPH.gfa SEQUENCES.fa[.gz]
A path named NAME or NAME:START-END must equal NAME[START:END] of the FASTA (whole NAME when no range).
Prints one TSV row: graph, segments, segment bp, links, paths, FASTA sequences, sequences with a path, paths equal to
their sequence, paths that differ, FASTA bp without a path. Exits 1 if a path differs or names a missing sequence."""
import gzip, re, sys, time
gfa, fa = sys.argv[1:3]
def log(m): print(f"[{time.strftime('%F %T %Z')}] gfa_check {gfa}: {m}", file=sys.stderr, flush=True)
seqs, name, buf = {}, None, []
for line in (gzip.open(fa, 'rt') if open(fa, 'rb').read(2) == b'\x1f\x8b' else open(fa)):
    if line.startswith('>'):
        if name: seqs[name] = ''.join(buf).upper()
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = ''.join(buf).upper()
seg, paths, nl = {}, [], 0
comp = str.maketrans('ACGTN', 'TGCAN')
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = f[2].upper()
    elif f[0] == 'L': nl += 1
    elif f[0] == 'P': paths.append((f[1], f[2]))
    elif f[0] == 'W': sys.exit('W lines are not handled')
ok, bad, covered = 0, [], set()
for pname, steps in paths:
    m = re.match(r'^(.*):(\d+)-(\d+)$', pname)
    sname, s, e = (m.group(1), int(m.group(2)), int(m.group(3))) if m and m.group(1) in seqs else (pname, None, None)
    if sname not in seqs: sys.exit(f'path {pname}: sequence {sname} not in {fa}')
    spelled = ''.join(seg[st[:-1]] if st[-1] == '+' else seg[st[:-1]][::-1].translate(comp) for st in steps.split(','))
    want = seqs[sname] if s is None else seqs[sname][s:e]
    covered.add(sname)
    if spelled == want: ok += 1
    else:
        bad.append(pname); log(f'path {pname} differs: {len(spelled)} bp spelled, {len(want)} bp expected')
missing = sum(len(v) for k, v in seqs.items() if k not in covered)
print('graph\tsegments\tsegment_bp\tlinks\tpaths\tfasta_sequences\tsequences_with_path\tpaths_equal\tpaths_differ\tfasta_bp_without_path')
print(f'{gfa}\t{len(seg)}\t{sum(map(len, seg.values()))}\t{nl}\t{len(paths)}\t{len(seqs)}\t{len(covered)}\t{ok}\t{len(bad)}\t{missing}')
log(f'{len(paths)} paths, {ok} equal to the input, {len(bad)} differ, {len(seqs) - len(covered)} sequences without a path ({missing} bp)')
sys.exit(1 if bad else 0)
