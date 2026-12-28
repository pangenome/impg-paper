"""Compares two folders with files of the same names: calls (which lines and columns differ) or fits (bytes). Usage: same.py calls|fits FOLDER_1 FOLDER_2"""
import glob, os, sys
kind, a, b = sys.argv[1:]; n = d = 0
for f in sorted(glob.glob(f'{a}/*')):
    g = f'{b}/{os.path.basename(f)}'; n += 1
    if kind == 'fits': d += open(f, 'rb').read() != open(g, 'rb').read(); continue
    A, B = ([l.rstrip('\n').split('\t') for l in open(x)] for x in (f, g)); assert len(A) == len(B); x = [(p, q) for p, q in zip(A, B) if p != q]; s = [(p, q) for p, q in x if p[3:5] == q[3:5]]
    print(os.path.basename(f), len(A) - 1, 'calls,', len(x), 'lines differ,', len(s), 'only in the score, by at most', max((abs(float(p[5]) - float(q[5])) for p, q in s), default=0), ', other names', len(x) - len(s), *[f'{p[1]} {p[2]}: {p[3:]} against {q[3:]}' for p, q in x if p[3:5] != q[3:5]][:4], sep=' ')
if kind == 'fits': print(n, 'files,', d, 'differ')
