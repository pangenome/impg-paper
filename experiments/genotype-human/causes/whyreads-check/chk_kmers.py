# Do the reads exist? k-mers of the 63 bases counted in the whole read set and in the recruited reads, over their copies in the person's whole assembly times the depth of the same sample-region (median over 60 other syncmers). No alignment, and only k-mers that the whole assembly has nowhere else than in the region ("own" k-mers).
# A read with errors still holds exact short k-mers: from the drop between 21 and 31 bases we extrapolate to 0 bases = share of the expected reads that exist at the place. chk_kmers.py JOBS [PERSON,...]   output: kmers.pkl, table on the screen
from chk_common import *; from concurrent.futures import ProcessPoolExecutor; from chk_context import repeat
KS=((21,slice(0,7)),(31,slice(7,12)),(41,slice(12,15)),(51,slice(15,18)),(63,slice(18,19)))
def one(s):
    I=pickle.load(open(f'{O}/scan/{s}.pkl','rb')); n=sum(len(v['q']) for v in I.values()); g=lambda f,c=1:np.fromfile(f'{O}/scan/{s}.{f}',np.int32).reshape(n,19,c) if os.path.exists(f'{O}/scan/{s}.{f}') else None
    AP,AS,AU,W,R,C=g('asm.hprc'),g('asm.hgsvc'),g('asm.unassigned'),g('whole',5),g('recruited'),g('copies'); out=[]; idx={}
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    for (t,r),v in I.items():
        a=v['first']; z=slice(a,a+len(v['q'])); hp=T[t][5] in('cmrg-hprc','sv-hprc'); A=(AP if hp else AS)[z,:,0].astype(float)+(0 if hp or AU is None else AU[z,:,0]); w=W[z].astype(float); rr=R[z,:,0].astype(float); c=C[z,:,0].astype(float); two=None if AP is None or AS is None else (AS if hp else AP)[z,:,0].astype(float)
        cnt=w[:,:,0]>=0; tot=np.where(cnt,w.sum(2),np.nan); own=cnt&(A>0)&(A==c); ctl=~v['low']; o=dict(t=t,r=r,s=s,ids=v['ids'],g='reads missing' if v['bad'] and v['cls'] else 'other cause' if v['bad'] else 'right',k=v['k'],N=v['N'],e=v['e'],low=v['low'],dec=v['dec'],A63=A[:,18],c63=c[:,18],R63=rr[:,18]); F=[];RR=[];SP=[];ALL=[];TW=[]
        for K,q in KS:
            with np.errstate(all='ignore'):
                m=own[:,q]; d=np.nanmedian((tot[:,q]/A[:,q])[ctl[:,None]&m]) if (ctl[:,None]&m).any() else np.nan; dr=np.median((rr[:,q]/c[:,q])[ctl[:,None]&m]) if (ctl[:,None]&m).any() else np.nan
                mean=lambda x,m:np.where(m.any(1),np.nansum(np.where(m,np.minimum(x,2),0),1)/np.maximum(m.sum(1),1),np.nan); F.append(mean(tot[:,q]/A[:,q]/d,m)); RR.append(mean(rr[:,q]/c[:,q]/dr,m)); SP.append(m.mean(1)); sh=cnt[:,q]&(A[:,q]>0); ALL.append(mean(tot[:,q]/A[:,q]/d,sh))
                if two is not None: TW.append((np.where(m,A[:,q],0).sum(1),np.where(m,two[:,q],0).sum(1)))
        o.update(F=np.array(F,np.float32),R=np.array(RR,np.float32),own=np.array(SP,np.float32),all=np.array(ALL,np.float32),two=np.array(TW,np.float32) if TW else None)
        m=own[:,:7]; o['place']=np.where(m[:,:,None],w[:,:7],0).sum(1)   # own 21-mers: reads in the region, within 20 kb, elsewhere on the chromosomes, on another sequence, unmapped
        o['rec21']=np.where(m,rr[:,:7],0).sum(1)
        if t in P4 and v['low'].any():   # tandem repeat: the first copy on the two sequences
            S=[x.split('\n')[1] for x in open(f'{O}/scan/true/{s}/{idx[t,r]}.fa').read().split('>')[1:]]; cum=[repeat(x) for x in S]; b=pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb'))[r] if False else None; o['cum']=None
            sq=[l.rstrip('\n').split('\t')[1] for l in LINES[a:a+len(v['q'])]]; tr=np.zeros(len(sq),bool)
            for j in np.flatnonzero(v['low']).tolist():
                for h in(0,1):
                    y=S[h].find(sq[j]); y=y if y>=0 else S[h].find(rc(sq[j]))
                    if y>=0: tr[j]=(cum[h][y+52]-cum[h][y])/52>=.5; break
            o['tr']=tr
        out.append(o)
    return out
def person(s):
    global LINES; f=f'{O}/kmers/{s}.pkl'
    if not os.path.exists(f): LINES=open(f'{O}/scan/{s}.targets').read().splitlines(); R=one(s); pickle.dump(R,open(f+'.tmp','wb')); os.rename(f+'.tmp',f); return s,len(R)
    return s,-1
if __name__=='__main__':
    os.makedirs(O+'/kmers',exist_ok=True); P=sys.argv[2].split(',') if len(sys.argv)>2 else [s for s in open(O+'/scan/people.txt').read().split() if os.path.exists(f'{O}/scan/{s}.reads.done')]
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for s,n in x.map(person,P): say(s,n)
