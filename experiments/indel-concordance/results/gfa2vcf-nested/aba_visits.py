#!/usr/bin/env python3
# ABA genotype and ABA path visits (ABA contig, offset, strand) of the boundary nodes of LV=0 records at S288C 444,000-449,300.
# Usage: aba_visits.py IMPG.vcf IMPG.gfa
import re, sys, collections
vcf, gfa = sys.argv[1], sys.argv[2]
hdr=None; recs=[]
for l in open(vcf):
    if l.startswith("#CHROM"): hdr=l.rstrip().split("\t")
    elif not l.startswith("#"):
        f=l.rstrip().split("\t"); p=int(f[1])
        if 444000<=p<=449300 and "LV=0" in f[7]: recs.append(f)
ia=hdr.index("ABA")
nodes=set()
for f in recs: nodes.update(re.findall(r"\d+", f[2]))
cnt=collections.Counter(); pos=collections.defaultdict(list); seglen={}
paths=[]
for l in open(gfa):
    if l[0]=="S": a=l.split("\t",3); seglen[a[1]]=len(a[2])
    elif l[0]=="P" and l.split("\t")[1].startswith("ABA#"): paths.append(l.split("\t"))
for p in paths:
    x=0
    for s in p[2].split(","):
        n=s[:-1]
        if n in nodes: cnt[n]+=1; pos[n].append((p[1].split("#")[2], x, s[-1]))
        x+=seglen[n]
multi=0
for f in recs:
    ids=re.findall(r"\d+", f[2]); a,b=ids[0],ids[-1]
    v=(cnt[a],cnt[b])
    if max(v)>1: multi+=1
    print(f[1], f[2], "ABA GT", f[ia], "visits", v, [ (c,q,o) for c,q,o in pos[a]][:3])
print("records", len(recs), "with an ABA boundary visited more than once", multi)
