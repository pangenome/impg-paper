# for each of the 326 regions: haplotype keys (sample#haplotype) with two or more complete copies (impg query of the region on the SYNG index), the case in which every anchor of both copies is dropped
import subprocess,os,collections,re,glob,csv,sys
from concurrent.futures import ThreadPoolExecutor
M='/moosefs/guarracino/impg-paper'; N=f'{M}/genotype-human-new/cmrg-new'; E=dict(os.environ,LD_LIBRARY_PATH=f'{M}/genotype-human-holdout/lib')
def q(c):
    A=f'{N}/graphs/syng/{c}/panel'; S=[f'{M}/genotype-human-sv/partitions/{c}.fa.gz',f'{M}/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/minimap2/{c}/{c}.fasta.gz']
    subprocess.run([f'{M}/genotype-human-rerun464/impg/impg','query','-a',A,'-b',f'{N}/graphs/syng/{c}/targets.bed','-d','10000','-o','bed','--sequence-files',*S,'-t','6','-O',f'one/q.{c}'],env=E,check=True,stderr=open(f'one/q.{c}.err','w'),stdout=subprocess.DEVNULL)
C=[f'chr{i}' for i in range(1,23)]
with ThreadPoolExecutor(8) as ex: list(ex.map(q,C))
o=open('why.tsv','w'); print('region','copies','keys_with_two_copies','U_keys',sep='\t',file=o)
for c in C:
    H=collections.defaultdict(list)
    for l in open(f'one/q.{c}.bed'):
        f=l.split('\t'); a,b=map(int,f[3].split('_')[1:3])
        if int(f[2])-int(f[1])>=.6*(b-a): H[f[3]].append('#'.join(f[0].split('#')[:2]))
    for r in (x.split('\t')[3].strip() for x in open(f'{N}/graphs/syng/{c}/targets.bed')):
        k=collections.Counter(H[r]); d=[x for x,v in k.items() if v>1]; print(r,len(H[r]),','.join(d),sum(x.endswith('#U') for x in d),sep='\t',file=o)
