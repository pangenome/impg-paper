import csv,sys,os
C,W=sys.argv[1:3]; T=lambda p:{r['sample']:r for r in csv.DictReader(open(p),delimiter='\t')}
V=sys.argv[3:]
runs=[('paper -d 25k',f'{W}/25k/score')]+[(f'{v} -d 25k',f'{C}/yeast/{v}.25k/score') for v in V]+[('paper -d 0',f'{W}/0/score')]+[(f'{v} -d 0',f'{C}/yeast/{v}.0/score') for v in V]+[('COSIGT, 406',f'{W}/cosigt/score-cosigt'),('paper, 406',f'{W}/cosigt/score-impg')]+[(f'{v}, 406',f'{C}/yeast/{v}.25k/score-cosigt') for v in V]
S=list(T(runs[0][1]+'/summary.tsv')); print('covered bases'.ljust(16),*(s[:12].rjust(12) for s in S))
for n,p in runs: t=T(p+'/summary.tsv'); print(n.ljust(16),*(t[s]['both_correct_bp_fraction'].rjust(12) for s in S))
