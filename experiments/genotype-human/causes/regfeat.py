# features of every CMRG region from its panel FASTA (HPRC panel, COSIGT's region sequences): length, GC, repeated 31-mers in the GRCh38 sequence, spread of the lengths in the panel
import gzip,glob,csv,collections,statistics as st,sys
from concurrent.futures import ProcessPoolExecutor
def rd(p):
    n=None; d={}
    for l in gzip.open(p,'rt'):
        if l[0]=='>': n=l[1:].split()[0]; d[n]=[]
        else: d[n].append(l.strip().upper())
    return {k:''.join(v) for k,v in d.items()}
def one(p):
    r=p.split('/')[-1].replace('.fasta.gz',''); d=rd(p); g=next((v for k,v in d.items() if 'grch38' in k.lower() or k.startswith('chr')),None)
    if not g: return r,None
    K=31; c=collections.Counter(g[i:i+K] for i in range(len(g)-K+1)); rep=sum(v for v in c.values() if v>1)/max(1,len(g)-K+1); L=[len(v) for v in d.values()]
    w=max((sum(x in 'GC' for x in g[i:i+500])/500 for i in range(0,max(1,len(g)-500),100)),default=0)
    return r,(len(g),sum(x in 'GC' for x in g)/len(g),w,rep,max(L)-min(L),st.pstdev(L),len(set(d.values())),len(d))
if __name__=='__main__':
    F=sorted(glob.glob(sys.argv[1])); print('region','length','gc','gc_max500','repeated31','len_range','len_sd','distinct','sequences',sep='\t')
    with ProcessPoolExecutor(40) as p:
        for r,v in p.map(one,F):
            print(r,*(v or ['NA']),sep='\t')
