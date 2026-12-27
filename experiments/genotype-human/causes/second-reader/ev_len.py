# loss against Locityper 1.8.2 by region length, 38 people, CMRG, from the table of the repository
import csv
R=[r for r in csv.DictReader(open('/home/guarracino/git/impg-paper/experiments/genotype-human/causes/results/where.tsv'),delimiter='\t') if r['test']=='cmrg-hprc']; n=lambda r:int(r['region'].split('_')[-1])-int(r['region'].split('_')[-2])
for p in('FastGA','wfmash','COSIGT','SYNG'):
    d=lambda a,b:sum(int(r['Locityper'])-int(r[p]) for r in R if a<=n(r)<b); T=d(0,9e9); print(p,'behind by',T,'| under 12 kb',d(0,12e3),f'({100*d(0,12e3)/T:.0f}%) | 12 to 30 kb',d(12e3,3e4),f'({100*d(12e3,3e4)/T:.0f}%) | over 30 kb',d(3e4,9e9),f'({100*d(3e4,9e9)/T:.0f}%)')
