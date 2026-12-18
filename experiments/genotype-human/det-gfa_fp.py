# GFA fingerprint independent of node ids, node order and node orientation
import sys, hashlib
seg, paths = {}, {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = f[2]
    elif f[0] == 'P': paths[f[1]] = f[2].split(',')
lab, h = {}, hashlib.md5()
for p in sorted(paths):
    out = []
    for s in paths[p]:
        n, o = s[:-1], s[-1]
        if n not in lab: lab[n] = (len(lab), o)   # label, orientation at first visit
        out.append(f'{lab[n][0]}{"=" if o == lab[n][1] else "x"}{len(seg[n])}')
    h.update((p + ':' + ','.join(out) + '\n').encode())
print(sys.argv[1], 'nodes', len(seg), 'paths', len(paths), 'topology', h.hexdigest()[:12])
