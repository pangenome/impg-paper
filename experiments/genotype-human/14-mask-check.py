#!/usr/bin/env python3
"""graph.cosigt diagnostic: per region, how many nodes of the impg region graph separate haplotypes (path coverages differ)
before and after COSIGT's node mask (panplexity + coverage outliers, graph/REGION/cosigt/g.mask.tsv). When no kept node
separates haplotypes, every pair has the same cosine and cosigt reports the first pair it enumerates.
Usage: 14-mask-check.py OUT.tsv THREADS"""
import gzip, os, sys
from concurrent.futures import ProcessPoolExecutor
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'
def one(r):
    d = f'{W}/graph/{r}/cosigt'
    with gzip.open(f'{d}/paths.tsv.gz', 'rt') as f:
        f.readline(); P = [list(map(float, l.rstrip('\n').split('\t')[1:])) for l in f]
    mask = [int(l) for l in open(f'{d}/g.mask.tsv')]
    n = len(P[0]); var = [i for i in range(n) if len({p[i] for p in P}) > 1]
    keep = [i for i in var if mask[i] == 1]
    ones = sum(1 for i in range(n) if abs(sum(p[i] for p in P) / len(P) - 1) < 1e-9)
    return f'{r}\t{len(P)}\t{n}\t{ones}\t{sum(mask)}\t{len(var)}\t{len(keep)}'
regs = sorted(x for x in os.listdir(f'{W}/graph') if x.startswith('chr') and os.path.isdir(f'{W}/graph/{x}'))
with ProcessPoolExecutor(int(sys.argv[2])) as ex: res = list(ex.map(one, regs))
with open(sys.argv[1], 'w') as o:
    o.write('region\tpaths\tnodes\tnodes_mean_path_coverage_1\tnodes_kept_by_mask\tnodes_separating_haplotypes\tseparating_nodes_kept\n')
    o.write('\n'.join(res) + '\n')
print(f'{len(res)} regions, {sum(1 for x in res if x.endswith(chr(9) + "0"))} with no separating node kept', file=sys.stderr)
