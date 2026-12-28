# Panel sequences (one line each, with an index) and syncmer walks with positions of every region of a panel, as local files. whyreads_prep.py PANEL JOBS
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
def seq(a):
    p,r,f=a; o=f'{W}/seq/{p}/{r}'; ix={}; n=0
    with open(o+'.fa','w') as w:
        name=None; buf=[]
        def put():
            nonlocal n
            if name is None: return
            s=''.join(buf).upper(); c,x,y=split(name); assert len(s)==y-x,(r,name,len(s),y-x); w.write(f'>{name}\n'); n+=len(name)+2; ix[name]=(n,len(s)); w.write(s+'\n'); n+=len(s)+1
        for l in gzip.open(f,'rt'):
            if l[0]=='>': put(); name=l[1:].split()[0]; buf=[]
            else: buf.append(l.strip())
        put()
    pickle.dump(ix,open(o+'.ix','wb')); return len(ix)
def walk(a):   # W lines of the position dump: syncmer (sign = orientation) and start on the forward strand of the contig
    p,f=a; k=0
    with tarfile.open(f) as T:
        for m in T:
            if 'grch38' not in m.name: continue
            names=[]; ids=[]; pos=[]; off=[0]
            for l in io.TextIOWrapper(T.extractfile(m)):
                if l[0]!='W': continue
                x=l.rstrip('\n').split('\t'); names.append((x[1],int(x[2]),int(x[3]))); y=np.array([v.split(':') for v in x[5].split(',')],dtype=np.int64); ids.append(y[:,0]); pos.append(y[:,1]); off.append(off[-1]+len(y))
            r=re.sub(r'.*(chr.*)\.tsv',r'\1',m.name); np.savez(f'{W}/walk/{p}/{r}.npz',names=np.array(names,dtype=object),ids=np.concatenate(ids).astype(np.int32),pos=np.concatenate(pos),off=np.array(off)); k+=1
    return k
if __name__=='__main__':
    p=sys.argv[1]; [os.makedirs(f'{W}/{d}/{p}',exist_ok=True) for d in('seq','walk')]; A=[(p,*l.rstrip('\n').split('\t')) for l in open(SEQS[p])]; F=sorted(glob.glob(f'{D}/pos/{p}/*.tar.gz'))
    with ProcessPoolExecutor(int(sys.argv[2])) as x: n=list(x.map(seq,A)); k=list(x.map(walk,[(p,f) for f in F]))
    log('prep',p,'regions',len(A),'sequences',sum(n),'walk files',len(F),'regions with walks',sum(k))
