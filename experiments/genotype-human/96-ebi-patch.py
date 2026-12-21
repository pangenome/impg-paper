#!/usr/bin/env python3
"""Repair an EBI download from two corrupt copies (93-sv-prep.sh asm, 2026-12-21).
EBI served HGSVC3 assemblies of the right size with a few blocks of about 200 wrong bytes, at random offsets that differ between downloads
(HG00358 hap2: 4 blocks, 793 bytes differ between an FTP and an HTTPS copy). We take the offsets where copies A and B differ (+-64 bytes),
fetch each block 3 times with an HTTP range request, keep the byte that at least 2 of the 3 range copies and A or B agree on, and write it
into A. The caller checks the md5 of A against the manifest; offsets corrupted in both copies at once stay undetected and fail that check.
Usage: 96-ebi-patch.py A B URL"""
import sys, time, urllib.request
a, b, url = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 96-ebi-patch: {m}", file=sys.stderr, flush=True)
diff, off, CH = [], 0, 1 << 24
with open(a, 'rb') as fa, open(b, 'rb') as fb:
    while True:
        x, y = fa.read(CH), fb.read(CH)
        if len(x) != len(y): raise SystemExit(f'{a} and {b} differ in size at {off}')
        if not x: break
        if x != y: diff += [off + i for i in range(len(x)) if x[i] != y[i]]
        off += len(x)
blocks = []
for p in diff:
    if blocks and p - 64 <= blocks[-1][1]: blocks[-1][1] = p + 65
    else: blocks.append([max(0, p - 64), p + 65])
log(f'{a}: {len(diff)} bytes differ from {b} in {len(blocks)} blocks')
def get(s, e):
    for t in range(10):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers={'Range': f'bytes={s}-{e - 1}'}), timeout=120).read()
            if len(r) == e - s: return r
            log(f'range {s}-{e}: {len(r)} bytes, retry')
        except Exception as ex: log(f'range {s}-{e}: {ex}, retry {t + 1}')
        time.sleep(10)
    raise SystemExit(f'range {s}-{e}: no complete answer in 10 tries')
fixed = 0
with open(a, 'r+b') as fa, open(b, 'rb') as fb:
    for s, e in blocks:
        fa.seek(s); x = fa.read(e - s); fb.seek(s); y = fb.read(e - s)
        r = [get(s, e) for _ in range(3)]
        out = bytearray(x)
        for i in range(e - s):
            c = [x[i], y[i]] + [q[i] for q in r]
            best = max(set(c), key=c.count)
            if c.count(best) < 3: raise SystemExit(f'offset {s + i}: no byte with 3 of 5 votes {c}')
            if best != x[i]: out[i] = best; fixed += 1
        fa.seek(s); fa.write(out)
log(f'{a}: {fixed} bytes changed in {len(blocks)} blocks')
