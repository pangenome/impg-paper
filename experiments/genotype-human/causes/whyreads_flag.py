# 31-mers that only the scored regions have in the person's own whole assembly: a read of the whole read set that holds one comes from the region. whyreads_flag.py   output: target/PERSON.flag (one byte per 31-mer of target/PERSON.k31)
from whyreads_common import *
T=collections.Counter(); c31=lambda s,x:np.fromfile(f'{W}/scan/{s}.{x}.c31',np.uint32)
for s in open(W+'/people.txt').read().split():
    h=np.fromfile(f'{W}/target/{s}.here',np.int32); A=[c31(s,x) for x in('hprc','hgsvc') if os.path.exists(f'{W}/scan/{s}.{x}.c31')]; u=c31(s,'unassigned') if os.path.exists(f'{W}/scan/{s}.unassigned.c31') else np.zeros(len(h),np.uint32); assert A and all(len(a)==len(h) for a in(*A,u)),s
    own=h>0; one=own&np.all([a<=h for a in A],0); less=own&np.any([a<h for a in A],0); f=one&(u==0); f.astype(np.uint8).tofile(f'{W}/target/{s}.flag')
    n=dict(all=len(h),own=int(own.sum()),only_region=int(one.sum()),fewer_copies_than_the_region=int(less.sum()),also_in_an_unassigned_contig=int((one&(u>0)).sum()),flagged=int(f.sum())); T.update(n); log(s,len(A),'assemblies',n)
log('end',dict(T))
