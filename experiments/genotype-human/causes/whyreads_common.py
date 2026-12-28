# Paths and tables of the "why do the reads lack the 63 bases" analysis (whyreads_*.py), run on lambda01 in rescore/new/why-reads. HG00514 is left out as a person (the HGSVC withdrew its assembly), its haplotypes stay in the panels.
import sys,os,csv,io,re,gzip,glob,tarfile,collections,pickle,time
import numpy as np
from scipy.special import gammaln
csv.field_size_limit(10**9); W0='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new'; W=W0+'/why-reads'; OUT={'HG00514'}
M='/moosefs/guarracino/impg-paper'; H='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; D=M+'/genotype-human-new/dump'
TESTS=('cmrg-hprc','cmrg-hgsvc','sv-hgsvc','sv-hprc','cmrg-new','sv-new'); PANEL={'cmrg-new':'cmrg-hgsvc','sv-new':'sv-hprc'}   # test -> panel (the test whose people make the panel)
OWN={'cmrg-new':'cmrg-hprc','sv-new':'sv-hgsvc'}   # new people: the panel that holds their own sequences
SCORE={'cmrg-hgsvc':W0+'/un64/cmrg-hgsvc.syng.score.tsv','cmrg-hprc':W0+'/../r38.score.tsv','cmrg-new':W0+'/unassigned/cmrg-new.syng.score.tsv','sv-hgsvc':W0+'/un64/sv-hgsvc.syng.score.tsv','sv-hprc':W0+'/../sv-hprc.syng.score.tsv','sv-new':W0+'/sv-new.syng.score.tsv'}   # as go-cause.sh
SEQS={'cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/recruit.seqs.tsv','sv-hprc':M+'/genotype-human-cross/sv-hprc/recruit.seqs.tsv','sv-hgsvc':M+'/genotype-human-sv/recruit.seqs.tsv','cmrg-hprc':H+'/holdout/recruit.seqs.tsv'}
BAM={'cmrg-hprc':H+'/reads','cmrg-new':H+'/reads','cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/reads','sv-hgsvc':M+'/genotype-human-sv/reads','sv-new':M+'/genotype-human-sv/reads','sv-hprc':M+'/genotype-human-cross/sv-hprc/reads'}
REC={'cmrg-hprc':H+'/holdout/recruit','cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/recruit','sv-hgsvc':M+'/genotype-human-sv/recruit','sv-hprc':M+'/genotype-human-cross/sv-hprc/recruit','cmrg-new':M+'/genotype-human-new/cmrg-new/recruit','sv-new':M+'/genotype-human-new/sv-new/recruit'}
# FastGA graphs of the regions and the reads counted on their nodes (as gcnode.py)
N0=M+'/genotype-human-new'; GD={'cmrg-hgsvc':N0+'/cmrg-new','cmrg-hprc':N0+'/cmrg-hprc','sv-hprc':N0+'/sv-new','sv-hgsvc':M+'/genotype-human-sv'}
PK={'cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd','cmrg-hprc':M+'/genotype-human-full38/tux09/run/impgd','sv-hprc':M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd','sv-hgsvc':M+'/genotype-human-sv/out/tux09/run/impgd'}
RC=str.maketrans('ACGTNacgtn','TGCANTGCAN'); rcs=lambda s:s.translate(RC)[::-1]
def log(*a): print(time.strftime('[%F %T %Z]'),*a,flush=True)
def split(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
C2=np.full(256,4,np.uint8); C2[[65,67,71,84]]=[0,1,2,3]
def codes(s,k):   # canonical 2-bit codes of every k-mer (k<=31), -1 with a base that is not ACGT
    c=C2[np.frombuffer(s.encode(),np.uint8)]; n=len(c)-k+1
    if n<=0: return np.zeros(0,np.int64)
    f=np.zeros(n,np.uint64); v=np.zeros(n,np.uint64); bad=np.convolve(c==4,np.ones(k,int),'valid')>0; u=(c&3).astype(np.uint64)
    for i in range(k): f=(f<<np.uint64(2))|u[i:n+i]; v=(v<<np.uint64(2))|(np.uint64(3)-u[k-1-i:n+k-1-i])
    o=np.minimum(f,v).astype(np.int64); o[bad]=-1; return o
def recruited(t,s,r):   # the two files of recruited reads of a person and region
    c=r.split('_')[0]; d=f'{REC[t]}/{s}'
    if t=='cmrg-hprc' and s in('HG00438','HG00621','HG00673','HG00733','HG00735'): b=H+'/cosigt-run/results'; return f'{b}/samtools/fasta/{s}/{c}/{r}/{r}.mapped.fasta.gz',f'{b}/kfilt/{s}/{c}/{r}/{r}.unmapped.fasta.gz'
    return f'{d}/{r}.mapped.fa.gz',f'{d}/{r}.unmapped.fa.gz'
def sets(t):   # every scored sample-region of SYNG: (region, person) -> called pair, true pair (new people: the best pair of the panel), own pair, wrong, class (mxsum.py)
    new=t.endswith('new'); rel={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}.get(t,set()); best={}; mx={}; J={}
    for l in open(f'{W0}/mx.SYNG.{t}.tsv'):
        x=l.rstrip('\n').split('\t'); k=x[3]
        if k=='visible': a,b,c,d=map(float,x[4:8]); m=b>0 and a/b<.5; e=d>0 and c/d>=.5; k='missing and extra reads' if m and e else 'missing reads' if m else 'extra reads' if e else 'reads favour the true pair'
        mx[x[0],x[1]]=k
    if new:
        for r in csv.DictReader(open(f'{W0}/{t}.best.tsv'),delimiter='\t'):
            if r['status']=='ok': best.setdefault((r['sample'],r['region']),[]).append((r['best'],float(r['QV_best'])))
    for r in csv.DictReader(open(SCORE[t]),delimiter='\t'):
        if r['method'] not in('syng.x','syng.sv','syng.r38') or r['status']!='ok' or r['sample'] in rel|OUT or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
        q=[float(r['QV_1']),float(r['QV_2'])]; own=rf=(r['true_1'],r['true_2']); bad=min(q)<=33
        if new:
            b=best.get((r['sample'],r['region']))
            if not b or len(b)!=2: continue
            rf=tuple(x[0] for x in b); bad=sum(x[1]>33 for x in b)>sum(x>33 for x in q)
        k=(r['region'],r['sample']); J[k]=((r['pred_1'],r['pred_2']),rf,own,bad,mx.get(k,'not in mx') if bad else 'right')
    return J
def load(t,s,rows):   # counts of SYNG, copies, positions and sequences of the syncmers of the true pair, for every region of rows = [(region, value of sets())]
    p=PANEL.get(t,t); by=collections.defaultdict(dict)
    for r,v in rows: by[r.split('_')[0]][r]=v
    for c,rs in by.items():
        CN={}
        with tarfile.open(f'{D}/{t}/{c}.{s}.tar.gz') as T:
            for m in T:
                r=re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)
                if r not in rs: continue
                N={}; X=set()
                for l in io.TextIOWrapper(T.extractfile(m)):
                    if l[0]=='N': f=l.split('\t'); N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                CN[r]=(N,X)
        for r,(pr,tr,own,bad,cls) in rs.items():
            if r not in CN: yield r,(pr,tr,own,bad,cls),'no dump',None; continue
            N,X=CN[r]; z=np.load(f'{W}/walk/{p}/{r}.npz',allow_pickle=True); nm=[(x[0],int(x[1]),int(x[2])) for x in z['names']]; off=z['off']; ids=z['ids']; pos=z['pos']
            def ov(n): c0,a0,b0=split(n); y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
            q=[ov(x) for x in tr]; S=seqs(p,r,tr)
            if None in q or S is None: yield r,(pr,tr,own,bad,cls),'no candidate',None; continue
            K=collections.Counter(); win=[]; wn=[]; base=0; inside=collections.Counter()
            for i,x,y in zip(q,tr,S):
                a,b=off[i],off[i+1]; n=np.abs(ids[a:b]); _,a0,b0=split(x); K.update(n.tolist()); g=(pos[a:b]>=a0)&(pos[a:b]+63<=b0); win.append(pos[a:b][g]-a0+base); wn.append(n[g]); inside.update(n[g].tolist()); base+=len(y)
            v=[n for n in K if n not in X and inside[n]==K[n]]
            if not v: yield r,(pr,tr,own,bad,cls),'no syncmer outside of the mask',None; continue
            num={n:i for i,n in enumerate(v)}; k=np.array([K[n] for n in v]); N_=np.array([N.get(n,0) for n in v]); e=np.median(N_/k)
            if e==0: yield r,(pr,tr,own,bad,cls),'no reads',None; continue
            win=np.concatenate(win); wn=np.concatenate(wn); g=np.array([x in num for x in wn.tolist()],bool); win=win[g]; wid=np.array([num[x] for x in wn[g].tolist()]); J=''.join(S); first={}
            for w0,i in zip(win.tolist(),wid.tolist()): first.setdefault(i,w0)
            P=collections.Counter(); cq=[ov(x) for x in pr]   # copies in the called pair: the syncmers that only the true pair has decide the call
            if None not in cq: [P.update(np.abs(ids[off[i]:off[i+1]]).tolist()) for i in cq]
            yield r,(pr,tr,own,bad,cls),'ok',dict(v=np.array(v),k=k,N=N_,e=e,low=N_/k<.5*e,win=win,wid=wid,S=S,sq=[J[first[i]:first[i]+63] for i in range(len(v))],called=np.array([P.get(n,0) if None not in cq else -1 for n in v]))
def seqs(p,r,names):   # sequences of a region of a panel, None when one is missing
    ix=pickle.load(open(f'{W}/seq/{p}/{r}.ix','rb')); n=[x.split('(')[0] for x in names]
    if any(x not in ix for x in n): return None
    f=open(f'{W}/seq/{p}/{r}.fa'); o=[]
    for x in n: f.seek(ix[x][0]); o.append(f.read(ix[x][1]))
    return o
WC=['low','k','N','S','exact','agree','shared','other_seq','clip_short','clip_copies','clip_bad','clip_good','indel','subs','S_fw','exact_fw','S_rv','exact_rv','S_G','exact_G','S_C','exact_C','events','GC','homopolymer','tandem','period','g4_in','g4_near','skew','S_hom','k_hom','S_loc','lost','S_q','lowq','own']; I={c:i for i,c in enumerate(WC)}   # table of the syncmers of whyreads_place.py, own = copies in the person's own two sequences (last row, only in the tests with new people)
KIND={1:'agree',2:'shared',4:'indel',5:'subs',11:'clip_short',12:'clip_copies',13:'clip_bad',14:'clip_good',15:'clip_unknown',16:'adapter'}   # kinds of a read with differences over a low syncmer (16: clipped end with the adapter of the library, whyreads_ends.py)
def shares(T,e,pairs,foreign=None,lost=None):   # split of the missing reads of every low syncmer of a sample-region, in units of expected exact reads: columns = CAUSE
    # foreign: per read with differences, True when it comes from another place of the assembly of the person (then it does not count as a read of this place). lost: per syncmer, reads of the whole read set placed there that the recruitment did not take
    k=T[I['k']]; s0=np.median(T[I['S']]/k); P=s0*k; E=e*k; M=E-T[I['N']]; low=np.flatnonzero(T[0]>0); n=T.shape[1]; w=np.ones(pairs.shape[1]) if foreign is None else (~foreign[pairs[0]]).astype(float)
    kd=np.stack([np.bincount(pairs[1],weights=w*(pairs[2]==c),minlength=n) for c in KIND]); F=np.bincount(pairs[1],weights=1-w,minlength=n); S=T[I['S']]-F
    C=np.clip(E*(1-S/P),0,M); L=np.zeros(n) if lost is None else np.minimum(C,E*lost/P); kh=T[I['k_hom']]; Ph=s0*np.maximum(kh,1e-9); mm=np.ceil(1.5*Ph)-1
    # the reads of the place lie on the other haplotype: at least 1.5 x the expected reads there, minus what reads that fall at random give by chance (so chance does not add up)
    V=np.where((C>L)&(kh>0),np.minimum(C-L,np.where(T[I['S_hom']]>=1.5*Ph,T[I['S_hom']]-Ph,0)*E/P)-np.minimum(C-L,Ph*np.exp(mm*np.log(Ph)-Ph-gammaln(mm+1))*E/P),0)
    rest=M-C; d=kd.sum(0); fr=np.where(d>0,kd/np.maximum(d,1e-9),0); un=np.where(d>0,0,rest); return low,M[low],np.stack([L,V,C-L-V,*(rest*fr),un])[:,low],E[low],P[low],S[low],F[low]
CAUSE=['not recruited','on the other haplotype','no reads',*KIND.values(),'unclear']
