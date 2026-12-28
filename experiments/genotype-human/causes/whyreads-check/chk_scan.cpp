// Second reader: counts k-mers of 21, 31, 41, 51 and 63 bases (either strand) taken from the 63 bases of syncmers, in an assembly, in a whole read set or in the reads recruited for a region.
// chk_scan TARGETS REGIONS OUT asm FASTA.gz... | reads FILE REF THREADS | fasta LIST
// TARGETS: region index, 63 bases (sorted by region index). REGIONS: region index, test, chromosome, start, end. OUT: int32 [target][19][channel], asm and fasta 1 channel, reads 5 (in the region, within 20 kb, elsewhere on chr1-22 X Y M, other sequence, unmapped)
#include <htslib/sam.h>
#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <array>
#include <unordered_map>
typedef unsigned __int128 u128; typedef uint64_t u64; using namespace std;
static void die(const string&s){fprintf(stderr,"ERROR %s\n",s.c_str());exit(1);}
static const int KS[5]={21,31,41,51,63}; static const vector<int> OFF[5]={{0,7,14,21,28,35,42},{0,8,16,24,32},{0,11,22},{0,6,12},{0}};
static inline u64 hs(u128 x){u64 a=(u64)x*0x9E3779B97F4A7C15ULL,b=((u64)(x>>64)+0x632BE59BD9B4E019ULL)*0xD6E8FEB86659FD93ULL; a^=b; a^=a>>32; a*=0xD6E8FEB86659FD93ULL; return a^(a>>29);}
struct Tab{int k; u128 mask; vector<u128> key; vector<int> val; u64 m=0; vector<u128> uniq;
  void build(vector<u128>&v){sort(v.begin(),v.end()); v.erase(unique(v.begin(),v.end()),v.end()); uniq=v; u64 n=16; while(n<2*v.size())n*=2; m=n-1; key.assign(n,0); val.assign(n,-1);
    for(size_t i=0;i<v.size();i++){u64 h=hs(v[i])&m; while(val[h]>=0)h=(h+1)&m; key[h]=v[i]; val[h]=i;}}
  inline int get(u128 x)const{u64 h=hs(x)&m; while(val[h]>=0){if(key[h]==x)return val[h]; h=(h+1)&m;} return -1;}};
static Tab T[5]; static vector<u64> bits,small; static u64 bm; static int CH=1; static vector<int32_t> cnt[5]; static unsigned char code[256];
template<class F> static inline void roll(const unsigned char*s,int n,int k,F f){u128 a=0,b=0,mask=(((u128)1)<<(2*k))-1; int l=0; for(int i=0;i<n;i++){int c=s[i]; if(c>3){l=0;continue;} a=((a<<2)|c)&mask; b=(b>>2)|((u128)(3-c)<<(2*(k-1))); if(++l>=k)f(i-k+1,a<b?a:b);}}
static inline bool any21(const unsigned char*s,long n,vector<int>&hit,vector<long>*at=nullptr){u64 a=0,b=0,mask=(1ULL<<42)-1; int l=0; hit.clear(); for(long i=0;i<n;i++){int c=s[i]; if(c>3){l=0;continue;} a=((a<<2)|c)&mask; b=(b>>2)|((u64)(3-c)<<40); if(++l>=21){u64 x=a<b?a:b,h=(x*0x9E3779B97F4A7C15ULL)>>34,g=h>>6; if(__builtin_expect(small[g>>6]>>(g&63)&1,0)&&(bits[h>>6]>>(h&63)&1)){int j=T[0].get(x); if(j>=0){hit.push_back(j); if(at)at->push_back(i-20);}}}} return !hit.empty();}
int main(int c,char**v){
  if(c<6)die("arguments"); memset(code,4,256); const char*B="ACGT",*Bl="acgt"; for(int i=0;i<4;i++)code[(int)B[i]]=code[(int)Bl[i]]=i;
  vector<int> reg; vector<string> sq; {ifstream f(v[1]); string l; while(getline(f,l)){size_t t=l.find('\t'); reg.push_back(stoi(l.substr(0,t))); sq.push_back(l.substr(t+1)); if(sq.back().size()!=63)die("target of another length");}} size_t n=sq.size(); if(!n)die("no target");
  struct Rg{string chr; int a,b;}; vector<Rg> R; {ifstream f(v[2]); int i; string t,ch; int a,b; while(f>>i>>t>>ch>>a>>b){if(i!=(int)R.size())die("region index"); R.push_back({ch,a,b});}}
  string mode=v[4]; CH=mode=="reads"?5:1; vector<vector<u128>> all(5); vector<u128> tk(n*19);
  for(size_t i=0;i<n;i++){unsigned char s[63]; for(int j=0;j<63;j++){s[j]=code[(unsigned char)sq[i][j]]; if(s[j]>3)die("target with N");} int o=0; for(int q=0;q<5;q++)for(int f:OFF[q]){u128 x=0; roll(s+f,KS[q],KS[q],[&](int,u128 y){x=y;}); tk[i*19+o++]=x; all[q].push_back(x);}}
  vector<char> many(n*19,0); if(mode=="reads"&&c>8){for(int a=8;a<c;a++){vector<int32_t> A(n*19); FILE*f=fopen(v[a],"rb"); if(!f||fread(A.data(),4,A.size(),f)!=A.size())die("assembly counts"); fclose(f); for(size_t i=0;i<n*19;i++)if(A[i]>200)many[i]=1;}
    for(auto&w:all)w.clear(); for(size_t i=0;i<n;i++){int o=0; for(int q=0;q<5;q++)for(size_t z=0;z<OFF[q].size();z++,o++)if(!many[i*19+o])all[q].push_back(tk[i*19+o]);}}
  for(int q=0;q<5;q++){T[q].k=KS[q]; T[q].build(all[q]);} bits.assign(1<<24,0); small.assign(1<<18,0); for(u128 x:T[0].uniq){u64 h=((u64)x*0x9E3779B97F4A7C15ULL)>>34; bits[h>>6]|=1ULL<<(h&63); h>>=6; small[h>>6]|=1ULL<<(h&63);}
  vector<int> id(n*19); for(size_t i=0;i<n;i++){int o=0; for(int q=0;q<5;q++)for(size_t f=0;f<OFF[q].size();f++,o++)id[i*19+o]=T[q].get(tk[i*19+o]);}
  for(int q=0;q<5;q++)cnt[q].assign(T[q].uniq.size()*CH,0);
  fprintf(stderr,"targets %zu, k-mers %zu %zu %zu %zu %zu\n",n,T[0].uniq.size(),T[1].uniq.size(),T[2].uniq.size(),T[3].uniq.size(),T[4].uniq.size());
  vector<int32_t> out(n*19*CH,0); vector<int> hit;
  if(mode=="asm"){vector<unsigned char> s; vector<long> at; u64 bases=0; auto flush=[&](){if(s.empty())return; bases+=s.size(); any21(s.data(),s.size(),hit,&at); for(int j:hit)cnt[0][j]++; for(size_t i=0;i<at.size();){long a=max(0L,at[i]-42),b=at[i]+63; size_t k=i+1; while(k<at.size()&&at[k]-42<=b){b=at[k]+63; k++;} b=min(b,(long)s.size()); for(int q=1;q<5;q++)roll(s.data()+a,b-a,KS[q],[&](int,u128 x){int j=T[q].get(x); if(j>=0)cnt[q][j]++;}); i=k;} at.clear(); s.clear();};
    for(int a=5;a<c;a++){gzFile f=gzopen(v[a],"r"); if(!f)die(string("open ")+v[a]); gzbuffer(f,1<<20); static char buf[1<<20]; bool head=false,bol=true; int m; while((m=gzread(f,buf,sizeof buf))>0)for(int i=0;i<m;i++){char x=buf[i]; if(bol&&x=='>'){flush(); head=true;} bol=x=='\n'; if(bol){head=false;continue;} if(!head&&x!='\r')s.push_back(code[(unsigned char)x]);} if(m<0)die("read"); flush(); gzclose(f);} fprintf(stderr,"bases %llu\n",(unsigned long long)bases);}
  else if(mode=="reads"){samFile*f=sam_open(v[5],"r"); if(!f)die("open reads"); if(hts_set_fai_filename(f,(string(v[6])+".fai").c_str())&&f->format.format==cram)die("reference"); if(f->format.format==cram)hts_set_opt(f,CRAM_OPT_REQUIRED_FIELDS,SAM_FLAG|SAM_RNAME|SAM_POS|SAM_SEQ|SAM_CIGAR); hts_set_threads(f,atoi(v[7])); bam_hdr_t*h=sam_hdr_read(f); if(!h)die("header");
    vector<char> prim(h->n_targets,0); for(int t=0;t<h->n_targets;t++){string x=h->target_name[t]; if(x.size()<=5&&x.substr(0,3)=="chr"&&x!="chrEBV")prim[t]=1;}
    vector<vector<array<int,3>>> rk[5]; vector<int> rt(R.size()); for(size_t i=0;i<R.size();i++){rt[i]=bam_name2id(h,R[i].chr.c_str()); if(rt[i]<0)die("chromosome "+R[i].chr);} for(int q=0;q<5;q++)rk[q].resize(T[q].uniq.size());
    for(size_t i=0;i<n;i++){int o=0; for(int q=0;q<5;q++)for(size_t g=0;g<OFF[q].size();g++,o++){if(id[i*19+o]<0)continue; auto&w=rk[q][id[i*19+o]]; array<int,3> z={rt[reg[i]],R[reg[i]].a,R[reg[i]].b}; if(find(w.begin(),w.end(),z)==w.end())w.push_back(z);}}
    bam1_t*b=bam_init1(); int r; u64 nr=0,nh=0; vector<unsigned char> s; while((r=sam_read1(f,h,b))>=0){if(b->core.flag&0x900)continue; nr++; int l=b->core.l_qseq; s.resize(l); uint8_t*q4=bam_get_seq(b); static const unsigned char dec[16]={4,0,1,4,2,4,4,4,3,4,4,4,4,4,4,4}; for(int i=0;i<l;i++)s[i]=dec[bam_seqi(q4,i)];
      if(!any21(s.data(),l,hit))continue; nh++; int t=b->core.tid; long p=b->core.pos; bool un=b->core.flag&4;
      auto add=[&](int q,int j){int k=un?4:t<0?4:!prim[t]?3:2; if(k==2)for(auto&z:rk[q][j])if(z[0]==t){if(p<z[2]&&p+l>z[1]){k=0;break;} if(p<z[2]+20000&&p+l>z[1]-20000)k=1;} cnt[q][(size_t)j*CH+k]++;};
      for(int j:hit)add(0,j); for(int q=1;q<5;q++)roll(s.data(),l,KS[q],[&](int,u128 x){int j=T[q].get(x); if(j>=0)add(q,j);});}
    if(r<-1)die("truncated reads"); fprintf(stderr,"reads %llu, with a k-mer %llu\n",(unsigned long long)nr,(unsigned long long)nh);}
  else if(mode=="fasta"){   // LIST: region index, file, file ... ; every region counts only its own reads
    vector<size_t> first(R.size(),n),last(R.size(),0); for(size_t i=0;i<n;i++){first[reg[i]]=min(first[reg[i]],i); last[reg[i]]=max(last[reg[i]],i+1);} ifstream L(v[5]); string l; u64 nr=0; while(getline(L,l)){stringstream x(l); int g; string p; x>>g; for(int q=0;q<5;q++)fill(cnt[q].begin(),cnt[q].end(),0);
      while(x>>p){gzFile f=gzopen(p.c_str(),"r"); if(!f)die("open "+p); static char buf[1<<16]; vector<unsigned char> s; auto fl=[&](){if(s.empty())return; nr++; if(any21(s.data(),s.size(),hit)){for(int j:hit)cnt[0][j]++; for(int q=1;q<5;q++)roll(s.data(),s.size(),KS[q],[&](int,u128 y){int j=T[q].get(y); if(j>=0)cnt[q][j]++;});} s.clear();}; while(gzgets(f,buf,sizeof buf)){if(buf[0]=='>'){fl();continue;} for(char*y=buf;*y&&*y!='\n';y++)s.push_back(code[(unsigned char)*y]);} fl(); gzclose(f);}
      for(size_t i=first[g];i<last[g];i++){int o=0; for(int q=0;q<5;q++)for(size_t z=0;z<OFF[q].size();z++,o++)out[i*19+o]=cnt[q][id[i*19+o]];}} fprintf(stderr,"recruited reads %llu\n",(unsigned long long)nr);}
  else die("mode");
  if(mode!="fasta")for(size_t i=0;i<n;i++){int o=0; for(int q=0;q<5;q++)for(size_t z=0;z<OFF[q].size();z++,o++)for(int k=0;k<CH;k++)out[(i*19+o)*CH+k]=id[i*19+o]<0?-1:cnt[q][(size_t)id[i*19+o]*CH+k];}
  FILE*o=fopen(v[3],"wb"); if(!o||fwrite(out.data(),4,out.size(),o)!=out.size()||fclose(o))die("write"); return 0;}
