# column "reads favour the true pair" of the README table: rows whose nodes give no expected read on either side (b=0 and d=0), from the mx files of the repository scripts
import collections
N='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/'; T=('cmrg-hprc','cmrg-hgsvc','cmrg-new','sv-hprc','sv-hgsvc','sv-new'); F=collections.Counter(); Z=collections.Counter(); D=collections.Counter(); seen=set()
for p in('FastGA','wfmash','SYNG'):
    for q in T:
        try: L=[l.rstrip('\n').split('\t') for l in open(f'{N}mx.{p}.{q}.tsv')]
        except FileNotFoundError: continue
        for y in L:
            t,r,s,k,v=(q,y[0],y[1],y[3],y[4:]) if p=='SYNG' else (y[0],y[1],y[2],y[3],y[4:])
            if t not in T or s=='HG00514' or k!='visible' or (p,t,r,s) in seen: continue
            seen.add((p,t,r,s)); a,b,c,d,dn=map(float,v[:5]); m=b>0 and a/b<.5; e=d>0 and c/d>=.5
            if m or e: continue
            F[p,t]+=1; Z[p,t]+=b<=0 and d<=0; D[p,t]+=b<=0 and d<=0 and dn<=0
for k in F: print(*k,'reads favour the true pair',F[k],'| no expected read on either side',Z[k],'of which the median depth of the true pair is 0:',D[k])
print('sum',sum(F.values()),sum(Z.values()),sum(D.values()))
