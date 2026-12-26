# Do shorter syncmers lose where the mask removes more? Per CMRG region: share of candidate syncmers left out of the cosine (also carried outside the region) with 63, 41, 31 bases,
# against the change in haplotypes with QV > 33 (5 people). Logs of 117-mask-length.sh, scores of 113-syng-length.sh. python3 maskcmp.py
import re,glob,csv,collections,statistics as st
csv.field_size_limit(10**9); M="/moosefs/guarracino/impg-paper/genotype-human-syng-length/"; P="HG00438 HG00621 HG00673 HG00733 HG00735".split()
N=collections.defaultdict(dict)
for K in(63,41,31):
    for m in("keep","mask"):
        for f in glob.glob(f"{M}mask/{K}/*.{m}.log"):
            for x in re.finditer(r"\] (\S+): syncmer node weight sqrt-idf over (\d+) candidates, (\d+) nodes, (\d+) on every",open(f).read()): N[x[1].split("#")[-1]][K,m]=(int(x[2]),int(x[3]),int(x[4]))
def S(K):
    d=collections.Counter(); n=collections.Counter()
    for x in csv.DictReader(open(f"{M}{K}.score.tsv"),delimiter="\t"):
        if x["method"]=="syng.x" and x["sample"] in P and not x["status"].startswith("truth_"):
            k=(x["region"],x["gene"]); n[k]+=2; d[k]+=sum(x[q] not in("","NA") and float(x[q])>33 for q in("QV_1","QV_2"))
    return d,n
R={K:S(K) for K in(63,41,31)}; key=lambda r:re.sub(r"^(chr\w+)[_:](\d+)[_-](\d+)$",r"\1:\2-\3",r)
share=lambda v,K:1-v[K,"mask"][1]/v[K,"keep"][1]; use=lambda v,K:v[K,"mask"][1]-v[K,"mask"][2]
full=[r for r in N if len(N[r])==6]; print("regions with all six counts",len(full),"of",len(R[63][1])); print("example names",list(N)[:1],list(R[63][1])[:1])
def auc(a,b): return sum((x>y)+.5*(x==y) for x in a for y in b)/(len(a)*len(b)) if a and b else float("nan")
for K in(63,41,31): s=[share(N[r],K) for r in full]; print(K,"bases: masked share median",round(st.median(s),4),"mean",round(st.mean(s),4),"regions over 0.5:",sum(x>.5 for x in s),"nodes median",st.median(N[r][K,"keep"][1] for r in full),"scored and not on every candidate, median",st.median(use(N[r],K) for r in full))
for K in(41,31):
    d={k:R[K][0][k]-R[63][0][k] for k in R[63][1] if key(k[0]) in N and len(N[key(k[0])])==6}; g={c:[key(k[0]) for k in d if f(d[k])] for c,f in(("down",lambda x:x<0),("same",lambda x:x==0),("up",lambda x:x>0))}
    for c,r in g.items():
        if r: print(K,c,len(r),"regions, haplotypes",sum(d[k] for k in d if key(k[0]) in r),"| masked share at 63 median",round(st.median(share(N[x],63) for x in r),4),"| increase of the share median",round(st.median(share(N[x],K)-share(N[x],63) for x in r),4),"mean",round(st.mean(share(N[x],K)-share(N[x],63) for x in r),4))
    f=lambda c:[share(N[x],K)-share(N[x],63) for x in g[c]]; h=lambda c:[share(N[x],63) for x in g[c]]
    print(K,"rank of down against same: increase",round(auc(f("down"),f("same")),3),"share at 63",round(auc(h("down"),h("same")),3),"| up against same: increase",round(auc(f("up"),f("same")),3),"share at 63",round(auc(h("up"),h("same")),3))
    for k in sorted(d,key=lambda k:d[k])[:12]: v=N[key(k[0])]; print("  ",K,k[1],d[k],"share 63",round(share(v,63),3),K,round(share(v,K),3),"scored nodes that differ",use(v,63),use(v,K))
