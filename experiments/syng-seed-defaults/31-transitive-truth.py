"""Transitive runs of 30-transitive.sh against the minimap2 truth (syng-vs-paf-settings/regions/truth.tsv): pairs with at least half of the true sequence, true bp recovered, output bp.
Usage: python3 -I 31-transitive-truth.py   (on lambda01, prints)"""
import collections
S="/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-vs-paf-settings/"; D="/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-seed-defaults/dbg/trans/"
T={}
src=open(S+"scripts/05-eval.py").read(); i=src.index("def read_truth"); j=src.index("\ndef ",i+5) if "\ndef " in src[i+5:] else src.index("truth0 =")
exec("from collections import defaultdict\n"+src[i:j]); T=read_truth(S+"regions/truth.tsv")
R=[l.rstrip("\n").split("\t") for l in open(D+"r.bed")]; reg={r[3] for r in R}
k0=[k for k in T if k[0] in reg]; ivk=lambda k: sum(b-a for v in T[k][1].values() for a,b in v)
def rd(n):
    d=collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(D+n+".bed"): f=l.rstrip("\n").split("\t"); d[f[3],"#".join(f[0].split("#")[:2])][f[0]].append((int(f[1]),int(f[2])))
    return d
def merge(v):
    o=[]
    for a,b in sorted(v):
        if o and a<=o[-1][1]: o[-1][1]=max(o[-1][1],b)
        else: o.append([a,b])
    return o
def ov(x,y): return sum(max(0,min(b,d)-max(a,c)) for a,b in merge(x) for c,d in merge(y))
print("truth pairs of the 400 regions with sequence",sum(ivk(k)>0 for k in k0),"of",len(k0))
res={}
for n in ("old","only4","firsthop","new"):
    q=rd(n); hit=0; tb=ob=ot=0
    for k in k0:
        t=T[k][1]; o=sum(ov(q[k].get(c,[]),v) for c,v in t.items()) if k in q else 0
        b=ivk(k); tb+=b; ot+=o; hit+= b>0 and o>=0.5*b; 
        if k in q: ob+=sum(b2-a2 for v in q[k].values() for a2,b2 in merge(v))
    res[n]=q; print(f"{n}: pairs with at least half of the true sequence {hit}, true bp recovered {ot/tb:.4f}, output {ob/1e6:.1f} Mb merged, of it true {ot/ob:.4f}")
lost=[k for k in res["new"] if k not in res["firsthop"]]
print("lost pairs",len(lost),"with truth sequence",sum(k in T and ivk(k)>0 for k in lost),"overlapping it",sum(k in T and sum(ov(res["new"][k].get(c,[]),v) for c,v in T[k][1].items())>0 for k in lost))
