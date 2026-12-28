# 31-mers of the reads with differences (whyreads_place.py) and of the reads that were not recruited (whyreads_lost.py) that the person's region does not have, one file per person over all the tests, for a second scan of the whole assemblies: an error of the sequencer makes 31-mers that the assembly
# has nowhere, a read of another place brings 31-mers that the assembly has there. whyreads_foreign.py JOBS [TEST,...]   output: foreign/PERSON.k31, then whyreads_scan.sh foreign PERSON 1
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
def person(s):
    z=[]; n=0
    for t in TT:
        p=f'{W}/place/{t}/{s}.pkl'
        if os.path.exists(p):
            for v in pickle.load(open(p,'rb')).values():
                if v[0]=='ok': z+=[np.unique(v[10]['low'][0]),np.unique(v[10]['other'][0])]; n+=1
        p=f'{W}/lost/{t}/{s}.pkl'   # and those of the reads that were not recruited
        if os.path.exists(p): z+=[np.unique(v[5][0]) for v in pickle.load(open(p,'rb')).values() if v[5] is not None]
    u=np.unique(np.concatenate(z)) if z else np.zeros(0,np.int64); u.astype(np.uint64).tofile(f'{W}/foreign/{s}.k31'); open(f'{W}/foreign/{s}.k63','wb').close(); return s,n,len(u)
if __name__=='__main__':
    TT=sys.argv[2].split(',') if len(sys.argv)>2 else TESTS; os.makedirs(W+'/foreign',exist_ok=True); P=sorted({os.path.basename(p)[:-4] for t in TT for p in glob.glob(f'{W}/place/{t}/*.pkl')}); log('people',len(P),'tests',TT)
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for r in x.map(person,P): log(*r)
    open(W+'/foreign.txt','w').write('\n'.join(P)+'\n'); log('end')
