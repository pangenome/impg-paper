# Keep the first K ALT alleles of every record (AC, AF, AT trimmed to match, GT of dropped alleles set to "."). Usage: kalt.py IN.vcf K
import sys
k = int(sys.argv[2])
for l in open(sys.argv[1]):
    if l.startswith('#'): sys.stdout.write(l); continue
    f = l.rstrip('\n').split('\t')
    f[4] = ','.join(f[4].split(',')[:k])
    info = []
    for kv in f[7].split(';'):
        key, _, v = kv.partition('=')
        if key in ('AC', 'AF'): v = ','.join(v.split(',')[:k])
        if key == 'AT': v = ','.join(v.split(',')[:k + 1])
        info.append(key + ('=' + v if _ else ''))
    f[7] = ';'.join(info)
    f[9:] = ['|'.join(a if a == '.' or int(a) <= k else '.' for a in g.split('|')) for g in f[9:]]
    print('\t'.join(f))
