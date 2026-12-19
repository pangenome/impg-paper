#!/usr/bin/env python3
"""Path steps without an L line (impg 32933b8 can write a path that steps >n >n with no self link). Writes the GFA with those links added
(0M) to OUT and prints 'missing_links N' and each added link to stderr. Usage: 68-gfa-missing-links.py GFA OUT"""
import sys

gfa, out = sys.argv[1], sys.argv[2]
flip = {'+': '-', '-': '+'}
links, paths, lines = set(), [], []
for l in open(gfa):
    lines.append(l)
    c = l.rstrip('\n').split('\t')
    if c[0] == 'L':
        links.add((c[1], c[2], c[3], c[4])); links.add((c[3], flip[c[4]], c[1], flip[c[2]]))
    elif c[0] == 'P':
        paths.append((c[1], c[2].split(',')))
add = []
for name, steps in paths:
    for a, b in zip(steps, steps[1:]):
        k = (a[:-1], a[-1], b[:-1], b[-1])
        if k not in links:
            links.add(k); links.add((k[2], flip[k[3]], k[0], flip[k[1]])); add.append(k)
            print(f'missing link {k} in path {name}', file=sys.stderr)
i = next(j for j, l in enumerate(lines) if l[0] == 'P')   # added links go before the first P line
with open(out, 'w') as o:
    o.writelines(lines[:i]); o.writelines('L\t%s\t%s\t%s\t%s\t0M\n' % k for k in add); o.writelines(lines[i:])
print(f'missing_links {len(add)}', file=sys.stderr)
