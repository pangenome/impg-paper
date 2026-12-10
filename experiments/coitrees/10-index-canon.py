# Canonical md5 of an impg index (IMPGIDX4): the header bytes (magic, header, sequence index) plus every tree's
# bytes, ordered by target id instead of by file position. impg writes the trees in hash-map iteration order,
# which changes from run to run, so the raw md5 of the same content can differ.
# Usage: python3 10-index-canon.py INDEX...   -> one line per index: raw_md5 canonical_md5 n_trees header_md5
import hashlib, struct, sys

def varint(b, i):
    x = b[i]
    if x < 251:
        return x, i + 1
    n = {251: 2, 252: 4, 253: 8, 254: 16}[x]
    return int.from_bytes(b[i + 1:i + 1 + n], "little"), i + 1 + n

for path in sys.argv[1:]:
    b = open(path, "rb").read()
    if b[:8] != b"IMPGIDX4":
        raise SystemExit(f"{path}: magic {b[:8]!r} is not IMPGIDX4")
    fo = struct.unpack("<Q", b[8:16])[0]
    n, i = varint(b, fo)
    ent = []
    for _ in range(n):
        t, i = varint(b, i)
        o, i = varint(b, i)
        ent.append((o, t))
    if i != len(b):
        raise SystemExit(f"{path}: {len(b) - i} bytes after the forest map")
    ent.sort()
    h = hashlib.md5()
    header = b[16:ent[0][0]] if ent else b[16:fo]
    h.update(header)
    trees = []
    for k, (o, t) in enumerate(ent):
        end = ent[k + 1][0] if k + 1 < len(ent) else fo
        tid, _ = varint(b, o)
        if tid != t:
            raise SystemExit(f"{path}: tree at offset {o} starts with target {tid}, forest map says {t}")
        trees.append((t, b[o:end]))
    for t, data in sorted(trees):
        h.update(struct.pack("<I", t) + struct.pack("<Q", len(data)) + data)
    print(f"{path}\t{hashlib.md5(b).hexdigest()}\t{h.hexdigest()}\t{len(trees)}\t{hashlib.md5(header).hexdigest()}")
