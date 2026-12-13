"""Check that two GFAs spell the same sequence for every path (P lines), e.g. a graph before and after unchop.
Prints the number of nodes, paths, total path length and the md5 of all spelled paths of each graph.
Usage: python3 check-unchop.py A.gfa B.gfa"""
import sys, hashlib
COMP = bytes.maketrans(b'ACGTNacgtnRYKMSWBDHVrykmswbdhv', b'TGCANtgcanYRMKSWVHDByrmkswvhdb')
def spell(path):
    seq, paths = {}, {}
    for line in open(path, 'rb'):
        f = line.rstrip(b'\n').split(b'\t')
        if f[0] == b'S': seq[f[1]] = f[2]
        elif f[0] == b'P': paths[f[1]] = f[2]
    out = {}
    for name, steps in paths.items():
        parts = []
        for s in steps.split(b','):
            n, o = s[:-1], s[-1:]
            parts.append(seq[n] if o == b'+' else seq[n].translate(COMP)[::-1])
        out[name] = hashlib.md5(b''.join(parts)).hexdigest()
    return len(seq), out
na, a = spell(sys.argv[1]); nb, b = spell(sys.argv[2])
print(f'{sys.argv[1]}: {na} nodes, {len(a)} paths, md5 of path md5s {hashlib.md5("".join(sorted(a.values())).encode()).hexdigest()}')
print(f'{sys.argv[2]}: {nb} nodes, {len(b)} paths, md5 of path md5s {hashlib.md5("".join(sorted(b.values())).encode()).hexdigest()}')
diff = [k for k in a if a[k] != b.get(k)] + [k for k in b if k not in a]
print(f'paths with a different sequence: {len(diff)}')
sys.exit(1 if diff else 0)
