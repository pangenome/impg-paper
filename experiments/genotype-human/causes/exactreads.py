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
    low={n for x,k,n in v if x<.5*e}; seed=collections.defaultdict(list); near=collections.Counter(); H=[y for (cc,a0,b0),y in S.items() for z in tr if split(z)[0]==cc and min(b0,split(z)[2])>max(a0,split(z)[1])]; H=''.join('#'+y.upper()+'#'+y.upper().translate(rc)[::-1] for y in H); own={H[i:i+63] for i in range(len(H)-62)}
    for n in low:
        for sq in(G[n],G[n].translate(rc)[::-1]):
            for o in(0,21,42): seed[sq[o:o+21]].append((o,sq,n))
    cnt=collections.Counter(); seen=set(); ws={}
    for l0 in open(f'{LL}/{c}/{s}.reads.list'):
        b=os.path.basename(l0.strip())
        if not b.startswith(r): continue
        h=None
        for l in gzip.open(f'{RD}/{s}/{b}','rt'):
            if l[0]=='>': h=l; continue
            y=l.strip().upper()
            if (h,y) in seen: continue
            seen.add((h,y)); z={want[y[i:i+63]] for i in range(len(y)-62) if y[i:i+63] in want}
            for n in z: cnt[n]+=1
            nr={}
            for i in range(len(y)-20):
                for o,sq,n in seed.get(y[i:i+21],()):
                    j=i-o
                    if n not in z and 0<=j<=len(y)-63:
                        d=sum(p!=q2 for p,q2 in zip(y[j:j+63],sq))
                        if 1<=d<=6 and y[j:j+63] not in own: nr[n]=min(y[j:j+63],y[j:j+63].translate(rc)[::-1])
            for n,yy in nr.items(): near[n]+=1; ws.setdefault(n,collections.Counter())[yy]+=1
    o=collections.defaultdict(lambda:[0,0,0,0.,0,0,0,0])
    for x,k,n in v:
        cl='under half' if x<.5*e else 'other'; u=o[cl]; u[0]+=1; u[1]+=x*k; u[2]+=cnt[n]; u[3]+=e*k; u[4]+=near[n]; u[5]+=near[n]+cnt[n]>=.5*e*k; h=near[n]>=3; u[6]+=h; u[7]+=h and max(ws[n].values())>=.5*near[n]
    return r,s,{k:tuple(x) for k,x in o.items()},e
if __name__=='__main__':
    W2=[l.rstrip('\n').split('\t') for l in open('syngcls.cmrg-hgsvc.tsv')]; bad=collections.defaultdict(list)
    for x in W2:
        if x[2]=='True' and x[3]=='visible' and float(x[14])>0 and float(x[13])/float(x[14])<.5: bad[x[0]].append(x[1])
    T3={(r['region'],r['sample']):(r['true_1'],r['true_2']) for r in csv.DictReader(open('un64/cmrg-hgsvc.syng.score.tsv'),delimiter='\t') if r['method']=='syng.x'}
    J=[(r,s,T3[r,s]) for r in sorted(bad,key=lambda r:-len(bad[r]))[:int(A0[1])] for s in bad[r][:int(A0[2])]]; S=collections.defaultdict(lambda:[0,0,0,0.,0,0,0,0])
    TT=open('exactreads.tsv','w')
    with ProcessPoolExecutor(int(A0[3])) as x:
        for y in x.map(job,J):
            if y is None: continue
            r,s,o,e=y; print(r,s,e,o,sep='\t',file=TT)
            if len(J)<40: print(r,s,'depth',e,{k:f'syncmers {a}, SYNG {b/d:.2f}, exact reads {c/d:.2f}, with 1 to 6 differences {f/d:.2f} of the expected' for k,(a,b,c,d,f,p5,p6,p7) in o.items()})
            for k,z in o.items():
                for i in range(8): S[k][i]+=z[i]
    print('person-regions',len(J),'regions',len({r for r,_,_ in J})); [print(k,f'syncmers {a}, SYNG {b/d:.2f}, reads with the exact 63 bases {c/d:.2f}, reads with 1 to 6 differences from it and from every other place of the true pair {f/d:.2f} of the expected; syncmers where exact plus near reads reach half of the expected {p5} ({100*p5/a:.1f}%); with 3 or more near reads {p6}, of these with one same sequence in at least half of the near reads {p7}') for k,(a,b,c,d,f,p5,p6,p7) in S.items()]
