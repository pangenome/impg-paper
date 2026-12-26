# SYNG errors that missing reads do not explain (near ratio from 0.5): cross with the counts on the called pair (mx), with the counterfactual (syngcls) and with the regions
import collections,csv,statistics as st
for t in('cmrg-hprc','cmrg-hgsvc'):
    R=lambda f:{(x[0],x[1]):x for x in(l.rstrip('\n').split('\t') for l in open(f))}
    N,M,C=R(f'near.SYNG.{t}.tsv'),R(f'mx.SYNG.{t}.tsv'),R(f'syngcls.{t}.tsv'); W=[k for k,x in N.items() if x[2]=='True']; c=collections.Counter(); z=collections.Counter(); g=collections.Counter(); al=collections.Counter(k[0] for k in W); nt=collections.Counter(k[0] for k in N); v=[]; lo=[]
    for k in W:
        x=N[k]
        if len(x)<8 or float(x[5])<=0: c['no contrast']+=1; continue
        r=float(x[4])/float(x[5])
        if r<.5: c['near under 0.5']+=1; continue
        if x[3]!='visible': c['rest, '+x[3]]+=1; continue
        a,b,c1,d=map(float,M[k][4:8]); m=a/b if b>0 else None; e=c1/d if d>0 else None; v.append((m,e)); g[k[0]]+=1; z[C[k][4]]+=1
        c['rest, own copies of the true pair against the called one under 0.5'+(', called over 0.5' if e is not None and e>=.5 else '') if m is not None and m<.5 else 'rest, true over 0.5, called '+('over' if e is not None and e>=.5 else 'under')+' 0.5']+=1
    print(t,len(W),dict(c)); print('  counterfactual',dict(z)); print('  regions',len(g),[(r,n,f'of {al[r]} wrong',f'{nt[r]} people') for r,n in g.most_common(14)]); q=[x[0] for x in v if x[0] is not None]; e=[x[1] for x in v if x[1] is not None]; print('  median true',round(st.median(q),2),'called',round(st.median(e),2))
