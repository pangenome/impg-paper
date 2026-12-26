# control of the causes: wrong (mx.*) and right (mxr.*) sample-regions whose called pair differs from the true pair in features with weight, how often reads miss on the true pair and sit on the called pair
import collections,glob,statistics as st
def rows(f):
    al=f.split('.')[1]
    for l in open(f):
        x=l.rstrip('\n').split('\t'); t,k,v=(f.split('.')[2],x[3],x[4:]) if al=='SYNG' else (x[0],x[3],x[4:])
        yield al,t,k,v
done={tuple(l.split()[:2]) for l in open('go-mxr.log') if l.split()[0] in('FastGA','wfmash','SYNG')}   # only the counts that ended
S=collections.defaultdict(lambda:[0,0,0,0,[],[]])
for f in sorted(glob.glob('mx.*.tsv')+glob.glob('mxr.*.tsv')):
    if tuple(f.split('.')[1:3]) not in done: continue
    for al,t,k,v in rows(f):
        s=S[al,t,'wrong' if f.startswith('mx.') else 'right']; s[0]+=1
        if k!='visible': continue
        a,b,c,d=map(float,v[:4]); s[1]+=1; m=b>0 and a/b<.5; e=d>0 and c/d>=.5; s[2]+=m; s[3]+=e
        if b>0: s[4].append(a/b)
        if d>0: s[5].append(c/d)
print('program\ttest\tcalls\tsample_regions\tvisible\tmissing\tmissing_pct\textra\textra_pct\tmedian_true\tmedian_called')
for (al,t,w),s in sorted(S.items()):
    if s[1]: print(al,t,w,s[0],s[1],s[2],f'{100*s[2]/s[1]:.1f}',s[3],f'{100*s[3]/s[1]:.1f}',f'{st.median(s[4]):.2f}' if s[4] else 'NA',f'{st.median(s[5]):.2f}' if s[5] else 'NA',sep='\t')
