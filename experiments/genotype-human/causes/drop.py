# SYNG, wrong and visible sample-regions: do reads miss on the true pair, or do extra reads sit on the called pair? drop.py TEST
import csv,collections,statistics as st,sys
t=sys.argv[1]; F={r['region']:r for r in csv.DictReader(open('feat.hprc.sv.tsv' if t[0]=='s' else 'feat.hgsvc.cmrg.tsv'),delimiter='\t')}
L=[l.rstrip('\n').split('\t') for l in open(f'syngcls.{t}.tsv')]; V=[x for x in L if x[2]=='True' and x[3]=='visible' and len(x)>18]; f=lambda x,i:float(x[i])
C=collections.Counter(); R=collections.defaultdict(list)
for x in V:
    a=f(x,13)/f(x,14) if f(x,14)>0 else None; b=f(x,16)/f(x,17) if f(x,17)>0 else (9.0 if f(x,16)>0 else 0)
    # x[12] number of true-pair syncmers with more copies than the called pair, x[13] reads seen, x[14] reads expected, x[15..17] the same for the called pair, x[18] true syncmers without reads
    k='no differing syncmer, only edges' if x[12]=='0' and x[15]=='0' else ('true pair short of reads (<0.5)' if a is not None and a<.5 else 'true pair with its reads (>=0.5)' if a is not None else 'true pair has no syncmer of its own')
    C[k]+=1; R[k].append((a,b))
print(t,'visible wrong',len(V))
for k,n in C.most_common(): A=[x for x,_ in R[k] if x is not None]; print(f' {k}: {n} ({100*n/len(V):.1f}%)','median seen/expected on the true-only syncmers',round(st.median(A),2) if A else 'none')
g=collections.defaultdict(list); w=collections.Counter()
for x in V: g[x[0]].append(f(x,18)); w[x[0]]+=1
print(' regions',len(g),'top',[(F[r].get('gene',r),n,'gc500 '+F[r]['gc_max500'][:5],'rep '+F[r]['repeated31'][:5]) for r,n in w.most_common(8) if r in F]); print(' median number of true-only syncmers',st.median(f(x,12) for x in V),'called-only',st.median(f(x,15) for x in V))
