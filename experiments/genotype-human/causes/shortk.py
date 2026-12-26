# Syncmers of the true pair with few reads: do the reads hold the exact 63 bases (then SYNG drops them), or not (then the reads differ)? Reads of the person counted directly, both strands.
import sys,csv,glob,tarfile,io,collections,os,gzip,statistics as st
from concurrent.futures import ProcessPoolExecutor
A0=sys.argv; sys.argv=['x','cmrg-hgsvc','un64/cmrg-hgsvc.syng.score.tsv']; src=open('gcnode.py').read(); exec(src.split("if __name__=='__main__':")[0]); RD=N0+'/../genotype-human-cross/cmrg-hgsvc/recruit'; LL=N0+'/../genotype-human-cross/cmrg-hgsvc/out/tux07/run/syng'
body=src[src.index("    r,rows=a;"):src.index("    Pn=[split(x) for x in P]")]
def job(a):
    r,s,tr=a; rows=[]; g=dict(globals()); g['a']=(r,rows); code='\n'.join(l[4:] for l in body.split('\n')).replace('return r,None',"raise SystemExit('no graph')").replace("G.setdefault(abs(n),gc(v[x-a0:x-a0+63]))","G.setdefault(abs(n),v[x-a0:x-a0+63].upper())"); exec(code,g); G,W,c,S=g['G'],g['W'],g['c'],g['S']
    names=[x[0] for x in W]; F=[collections.Counter(abs(n) for n,_ in w) for _,w in W]; q=[ov(names,x) for x in tr]
    if None in q: return None
    T2=F[q[0]]+F[q[1]]; N={}; X=set(); Tt=tarfile.open(f'{D}/{t}/{c}.{s}.tar.gz'); m=next(x for x in Tt if x.name.endswith(r+'.tsv'))
    for l in io.TextIOWrapper(Tt.extractfile(m)):
        if l[0]=='N': f=l.split('\t'); N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
    v=[(N.get(n,0)/k,k,n) for n,k in T2.items() if n not in X and n in G]; e=st.median(x[0] for x in v); want={}
    for x,k,n in v: want[G[n]]=n; want[G[n].translate(rc)[::-1]]=n
    KS=(63,51,41,31,21); cen={}; S2=g['S']; H=[y.upper() for (cc,a0,b0),y in S2.items() for z in tr if split(z)[0]==cc and min(b0,split(z)[2])>max(a0,split(z)[1])]
    for k0 in KS:
        d=cen[k0]={}; o=(63-k0)//2
        for x,k,n in v:
            z=G[n][o:o+k0]; d.setdefault(z,set()).add(n); d.setdefault(z.translate(rc)[::-1],set()).add(n)
    cnt=collections.Counter(); seen=set(); ws={}
    for l0 in open(f'{LL}/{c}/{s}.reads.list'):
        b=os.path.basename(l0.strip())
        if not b.startswith(r): continue
        h=None
        for l in gzip.open(f'{RD}/{s}/{b}','rt'):
            if l[0]=='>': h=l; continue
            y=l.strip().upper()
            if (h,y) in seen: continue
            seen.add((h,y))
            for k0 in KS:
                d=cen[k0]
                for n in {n for i in range(len(y)-k0+1) for n in d.get(y[i:i+k0],())}: cnt[k0,n]+=1
    o=collections.defaultdict(lambda:[0]*6)
    for x,k,n in v:
        if any(len(cen[k0][G[n][(63-k0)//2:(63+k0)//2]])>1 for k0 in KS): continue
        u=o['low' if x<.5*e else 'other']; u[0]+=k
        for i,k0 in enumerate(KS): u[i+1]+=cnt[k0,n]
    return r,s,{k:tuple(x) for k,x in o.items()},e
if __name__=='__main__':
    W2=[l.rstrip('\n').split('\t') for l in open('syngcls.cmrg-hgsvc.tsv')]; bad=collections.defaultdict(list)
    for x in W2:
        if x[2]=='True' and x[3]=='visible' and float(x[14])>0 and float(x[13])/float(x[14])<.5: bad[x[0]].append(x[1])
    T3={(r['region'],r['sample']):(r['true_1'],r['true_2']) for r in csv.DictReader(open('un64/cmrg-hgsvc.syng.score.tsv'),delimiter='\t') if r['method']=='syng.x'}
    J=[(r,s,T3[r,s]) for r in sorted(bad,key=lambda r:-len(bad[r]))[:int(A0[1])] for s in bad[r][:int(A0[2])]]; S=collections.defaultdict(lambda:[0]*6)
    TT=open('shortk.tsv','w')
    with ProcessPoolExecutor(int(A0[3])) as x:
        for y in x.map(job,J):
            if y is None: continue
            r,s,o,e=y; print(r,s,e,o,sep='\t',file=TT)
            for k,z in o.items():
                for i in range(6): S[k][i]+=z[i]
    print('person-regions',len(J),'syncmers whose central bases are in one syncmer only at every length, low',S['low'][0],'other',S['other'][0])
    for i,k0 in enumerate((63,51,41,31,21)): l,h=S['low'],S['other']; print(k0,f'bases: reads per copy, low {l[i+1]/l[0]:.2f} other {h[i+1]/h[0]:.2f} ratio {l[i+1]/l[0]/(h[i+1]/h[0]):.2f}')
