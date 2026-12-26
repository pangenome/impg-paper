# the outlier rule of the mask (nodes with mean path coverage outside Q1-1.5 IQR, Q3+1.5 IQR): regions where the upper limit is under 1, so the nodes that every sequence carries once are thrown away
import re,glob,os,csv,collections,gzip,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
src=open('maskall.py').read(); exec(src.split("if __name__=='__main__':")[0]); exec(open('where.py').read().split("t=sys.argv[1]")[0]); N=M+'/genotype-human-new/'
def lim(a):
    p,al,r=a; f=glob.glob(f'{P[p,al]}/{r}/*.cos.log')
    if not f: return None
    s=open(f[0]).read(); m=re.search(r'(\d+) of (\d+) nodes masked: low complexity (\d+).*?mean path coverage outside \[([-\d.]+), ([-\d.]+)\] (\d+)',s); return a,(int(m[1]),int(m[2]),int(m[3]),float(m[4]),float(m[5]),int(m[6])) if m else None
def cos(a):
    p,r=a; d=f'{G[p]}/cosigt/{r}'; f=glob.glob(d+f'/paths/{r}*.tsv.gz')
    if not f: return None
    with gzip.open(f[0],'rt') as h: h.readline(); X=np.array([l.rstrip('\n').split('\t')[1:] for l in h],float).mean(0)
    q1,q3=np.quantile(X,.25),np.quantile(X,.75); return (p,'cosigt',r),(0,len(X),0,q1-1.5*(q3-q1),q3+1.5*(q3-q1),int(((X<q1-1.5*(q3-q1))|(X>q3+1.5*(q3-q1))).sum()))
if __name__=='__main__':
    A={}; J=[(p,al,r) for p,al in P for r in os.listdir(P[p,al]) if '_' in r and os.path.isdir(f'{P[p,al]}/{r}')]
    for x in ThreadPoolExecutor(32).map(lim,J):
        if x and x[1]: A[x[0]]=x[1]
    JC=[(p,r) for p in('cmrg-hgsvc','cmrg-hprc','sv-hprc') for r in os.listdir(G[p]+'/cosigt') if r.count('_')==2]
    with ProcessPoolExecutor(24) as ex:
        for x in ex.map(cos,JC):
            if x: A[x[0]]=x[1]
    E=collections.defaultdict(lambda:[0,0]); gene={}
    for t in('cmrg-hgsvc','cmrg-hprc','sv-hprc','sv-hgsvc'):
        done=set()
        for g in T[t]:
            for f in sorted(glob.glob(g)):
                for r in csv.DictReader(open(f),delimiter='\t'):
                    n=nm(r['method']); k=(n,r['sample'],r['region'])
                    if not n or k in done or r['status']!='ok' or r['QV_1'] in('','NA'): continue
                    done.add(k); gene[r['region']]=r['gene']
                    for i in '12': e=E[t,n,r['region']]; e[0]+=float(r['QV_'+i])<=33; e[1]+=1
    out=open('outrule.tsv','w'); print('test','tool','region','gene','nodes','upper_limit','outliers','wrong','haplotypes','locityper_wrong',sep='\t',file=out)
    S=collections.defaultdict(lambda:[0]*6)
    for (p,al,r),(m,n,lc,lo,hi,o) in A.items():
        tool={'impgd':'FastGA','impgw':'wfmash','cosigt':'COSIGT'}[al]; w,h=E[p,tool,r]; l=E[p,'Locityper',r][0]; print(p,tool,r,gene.get(r,''),n,hi,o,w,h,l,sep='\t',file=out); s=S[p,tool,hi<1]; s[0]+=1; s[1]+=w; s[2]+=h; s[3]+=l; s[4]+=max(0,w-l)
    for k,s in sorted(S.items()): print(*k[:2],'upper limit under 1 (common nodes thrown away)' if k[2] else 'other regions','regions',s[0],f'wrong {s[1]} of {s[2]} ({100*s[1]/max(1,s[2]):.1f}%)','Locityper wrong',s[3],f'({100*s[3]/max(1,s[2]):.1f}%)')
    for r in('chr16_76429_86429','chr16_152245_166764','chr1_161649046_161681047'): print(r,gene.get(r),{(p,al):v for (p,al,q),v in A.items() if q==r and p=='cmrg-hgsvc'})
