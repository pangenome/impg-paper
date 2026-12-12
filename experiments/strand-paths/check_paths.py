#!/usr/bin/env python3
"""Check a GFA against the paths it must hold. Usage: check_paths.py GRAPH.gfa SEQS.fa NAME...
Each NAME (SEQ or SEQ:START-END) must be one P line that spells SEQ[START:END] on the forward strand.
Extra paths named SEQ or SEQ:START-END are checked the same way.
Prints one line: graph, expected, spelled right, missing, wrong, extra path names. Exits 1 unless all are right and no extra path is wrong."""
import re, sys
gfa, fa, names = sys.argv[1], sys.argv[2], sys.argv[3:]
seqs, n = {}, None
for line in open(fa):
    if line[0] == '>': n = line[1:].split()[0]; seqs[n] = ''
    else: seqs[n] += line.strip().upper()
comp = str.maketrans('ACGTN', 'TGCAN')
seg, paths = {}, {}
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = f[2].upper()
    elif f[0] == 'P': paths.setdefault(f[1], []).append(f[2])
def check(name):
    """None if the path spells its sequence, else what is wrong."""
    m = re.match(r'^(.*):(\d+)-(\d+)$', name)
    want = seqs[m.group(1)][int(m.group(2)):int(m.group(3))] if m and m.group(1) in seqs else seqs.get(name)
    if want is None: return 'unknown-sequence'
    got = ''.join(seg[s[:-1]] if s[-1] == '+' else seg[s[:-1]][::-1].translate(comp) for s in paths[name][0].split(','))
    return None if got == want else 'reverse-complement' if got == want[::-1].translate(comp) else 'differs'
ok, missing, wrong = 0, [], []
for name in names:
    if len(paths.get(name, [])) != 1: missing.append(name); continue
    r = check(name)
    if r is None: ok += 1
    else: wrong.append(f'{name}({r})')
extra = [f'{x}({check(x) or "right"})' for x in sorted(set(paths) - set(names))]
print(f'{gfa}\texpected {len(names)}\tright {ok}\tmissing {",".join(missing) or "-"}\twrong {",".join(wrong) or "-"}\textra {",".join(extra) or "-"}')
sys.exit(0 if ok == len(names) and all(x.endswith('(right)') for x in extra) else 1)
