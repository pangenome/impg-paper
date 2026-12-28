#!/usr/bin/env python3
"""Known answer for the common alignment, from the reviewer of this experiment: 43 S. cerevisiae-like, 3 S. paradoxus-like and 2 far sequences evolve from one ancestor by
substitutions and gaps, and every base keeps its identity, so the true alignment of every pair is known. Parts of 1.4 kb change slowly, the 0.6 kb between them fast.
make DIR LENGTH SEED GAP FAR LONG: GAP multiplies every rate of gaps, FAR is the share of substitutions of each far sequence, and with LONG 1 half of the S. cerevisiae-like
sequences lose 200 to 3,000 bp and a quarter gain 300 to 3,000 random bases. check DIR OUT: DIR/SET/SEED/{true.tsv,ind.tsv,pairs.tsv,sim.maf}"""
import collections, csv, itertools, random, sys, numpy as np
def evolve(s,sub,gap,rng,new):  # s: list of (id, base, fast); gap lengths: mean 4, one of ten with mean 60
    o=[]; k=0; ln=lambda: 1+int(rng.expovariate(1/(60 if rng.random()<.1 else 3)))
    while k<len(s):
        i,b,f=s[k]
        if rng.random()<gap*(2.5 if f else .4):
            if rng.random()<.5: k+=ln(); continue
            for _ in range(ln()): new[0]+=1; o.append((new[0],rng.choice("ACGT"),f))
        o.append((i,rng.choice([x for x in "ACGT" if x!=b]) if rng.random()<sub*(2.5 if f else 1) else b,f)); k+=1
    return o
def true(a,b):
    ba={i:c for i,c,_ in a}; bb={i:c for i,c,_ in b}; sh=ba.keys()&bb.keys(); M=sum(ba[i]==bb[i] for i in sh); g=0
    for s in (a,b):
        run=False
        for i,_,_ in s:
            if i in sh: run=False
            elif not run: run=True; g+=1
    return M,len(sh)-M,g
def cigar(q,t):
    T={i:k for k,(i,_,_) in enumerate(t)}; o=[]; k=0
    def add(n,c):
        if n:
            if o and o[-1][1]==c: o[-1][0]+=n
            else: o.append([n,c])
    for i,b,_ in q:
        if i in T: add(T[i]-k,"D"); add(1,"=" if t[T[i]][1]==b else "X"); k=T[i]+1
        else: add(1,"I")
    add(len(t)-k,"D"); return o
if sys.argv[1]=="make":
    D,n,rng,gap,far=sys.argv[2],int(sys.argv[3]),random.Random(int(sys.argv[4])),float(sys.argv[5]),float(sys.argv[6]); new=[n]; root=[(i,rng.choice("ACGT"),i%2000>=1400) for i in range(n)]
    cer=evolve(root,.04,.006*gap,rng,new); par=evolve(root,.04,.006*gap,rng,new); S={}
    for k in range(43): S[f"C{k}"]=evolve(cer,.003,.0005*gap,rng,new)
    if sys.argv[7]=="1":
        for k in range(1,43):
            s=S[f"C{k}"]
            if rng.random()<.5: p=rng.randrange(len(s)); del s[p:p+rng.randint(200,3000)]
            if rng.random()<.25: p=rng.randrange(len(s)); q=rng.randint(300,3000); s[p:p]=[(new[0]+1+i,rng.choice("ACGT"),False) for i in range(q)]; new[0]+=q
    for k in range(3): S[f"P{k}"]=evolve(par,.005,.0005*gap,rng,new)
    S["K"]=evolve(root,far,.015*gap,rng,new); S["E"]=evolve(root,far,.015*gap,rng,new); r=S["C0"]
    with open(D+"/sim.fa","w") as f: [print(f">{h}#0#chr1\n{''.join(b for _,b,_ in s)}",file=f) for h,s in S.items()]
    with open(D+"/sim.paf","w") as f:
        for h,s in S.items():
            if h!="C0": c=cigar(s,r); m=sum(a for a,o in c if o=="="); print(f"{h}#0#chr1",len(s),0,len(s),"+","C0#0#chr1",len(r),0,len(r),m,sum(a for a,_ in c),60,"cg:Z:"+"".join(f"{a}{o}" for a,o in c),sep="\t",file=f)
    with open(D+"/true.tsv","w") as f: [print(f"{a}#0#chr1",f"{b}#0#chr1",*true(S[a],S[b]),sep="\t",file=f) for a,b in itertools.combinations(S,2)]
else:
    import glob, os
    gc=lambda m,x,g:m/max(m+x+g,1); KIND={"CC":"cerevisiae","CP":"cerevisiae_paradoxus","CO":"cerevisiae_far","PP":"paradoxus","OP":"paradoxus_far","OO":"far"}; f=open(sys.argv[3],"w")
    print("set","pairs_of","regions","pairs","median_true_identity","median_ksw2",*(f"{n}_{x}" for n in ("printed","gap_runs_once","ksw2") for x in ("mean_minus_truth","above_0.01")),"gap_runs_once_and_ksw2_apart_by_0.01","gap_runs_once_nearer_to_the_truth","ksw2_nearer",sep="\t",file=f)
    for A in sorted(glob.glob(sys.argv[2]+"/*/")):
        V=collections.defaultdict(list); Q=glob.glob(A+"*/")
        for D in Q:
            T={}; tab=lambda p: csv.DictReader(open(D+p),delimiter="\t"); cut=lambda x:x.rsplit(":",1)[0]
            for l in open(D+"true.tsv"): a,b,*z=l.split(); T[a,b]=T[b,a]=gc(*map(int,z))
            P={(cut(r["group.a"]),cut(r["group.b"])):float(r["estimated.identity"]) for r in tab("ind.tsv")}; N=[l.split()[1] for l in open(D+"sim.maf") if l.startswith("s ")]
            for r in tab("pairs.tsv"): a,b=N[int(r["i"])],N[int(r["j"])]; V["".join(sorted("O" if x[0] in "KE" else x[0] for x in (a,b)))].append((T[a,b],P.get((a,b),0),*(gc(*(int(r[f"{k}_{x}"]) for x in ("eq","x","gaps"))) for k in ("msa","af"))))
        for k,n in KIND.items():
            v=np.array(V[k]); d=v[:,1:]-v[:,:1]; z=np.abs(v[:,2]-v[:,3])>.01; near=np.abs(d[:,1])<np.abs(d[:,2])
            print(os.path.basename(A[:-1]),n,len(Q),len(v),*(f"{np.median(v[:,i]):.4f}" for i in (0,3)),*(x for i in range(3) for x in (f"{d[:,i].mean():+.4f}",(np.abs(d[:,i])>.01).sum())),z.sum(),(z&near).sum(),(z&~near).sum(),sep="\t",file=f)
