// Counts of the target 63-mers and 31-mers of a person in a whole read set (CRAM or BAM, primary records only, once per read) or in whole assemblies (FASTA, every copy).
// whyreads_scan reads THREADS PREFIX OUT ALIGNMENT REF   PREFIX.k63 (two uint64 per syncmer), PREFIX.k31 (uint64), PREFIX.flag (one byte per 31-mer: 1 = write the reads that hold it)
// whyreads_scan fasta 1 PREFIX OUT FILE.fa.gz...
// OUT.c63, OUT.c31: uint32 counts. OUT.reads (reads only): flag, contig, position, mapping quality, two of its flagged 31-mers (index), bases in the direction of sequencing (names and qualities are not decoded, that halves the time)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <zlib.h>
#include <htslib/sam.h>
#include <htslib/hts.h>
using namespace std; typedef uint64_t u64; typedef unsigned __int128 u128;
static void die(const string&m){fprintf(stderr,"whyreads_scan: %s\n",m.c_str());exit(1);}
template<class T> static vector<T> slurp(const string&p,bool need=true){vector<T> v;FILE*f=fopen(p.c_str(),"rb");if(!f){if(need)die("cannot open "+p);return v;}fseek(f,0,SEEK_END);long n=ftell(f);rewind(f);v.resize(n/sizeof(T));if(n&&fread(v.data(),1,n,f)!=(size_t)n)die("short read "+p);fclose(f);return v;}
static inline u64 mix(u64 x){x^=x>>32;x*=0xd6e8feb86659fd93ULL;x^=x>>32;return x;}
// 31-mer -> index in k31 (or none) and a range of the 63-mers with this centre
struct Slot{u64 key;int32_t i31;int32_t head;}; vector<Slot> H; u64 HM; vector<u64> bloom(1<<20);   // blocked Bloom filter, 8 MB, three bits per 31-mer in one word
static Slot& slot(u64 c){u64 h=mix(c)&HM;while(H[h].key!=~0ULL&&H[h].key!=c)h=(h+1)&HM;return H[h];}
static inline u64 bits(u64 h){return 1ULL<<(h&63)|1ULL<<(h>>6&63)|1ULL<<(h>>12&63);}
static inline bool maybe(u64 c){u64 h=mix(c),b=bits(h);return (bloom[h>>44]&b)==b;}
static void put(u64 c){u64 h=mix(c);bloom[h>>44]|=bits(h);Slot&s=slot(c);if(s.key==~0ULL){s.key=c;s.i31=-1;s.head=-1;}}
vector<u128> K63;vector<int32_t> nxt;vector<u64> K31;vector<uint8_t> flag;vector<uint32_t> C63,C31;
// first filter of a read: its K1-mers at every (32-K1)th base (every 31-mer holds one of them) against the K1-mers of the flagged 31-mers
#ifndef K1
#define K1 24
#endif
vector<u64> pre(1<<20); const int ST=32-K1; const u64 MK=(1ULL<<(2*K1))-1;
static void put1(u64 c){for(int j=0;j<ST;j++){u64 f=c>>(2*j)&MK,r=0,x=f;for(int i=0;i<K1;i++){r=r<<2|(3-(x&3));x>>=2;}u64 h=mix(min(f,r));pre[h>>44]|=bits(h);}}
static bool any(const uint8_t*s,int n){u64 f=0,r=0;int len=0,q=K1-1;for(int i=0;i<n;i++){uint8_t c=s[i];if(c>3)len=0;f=(f<<2|(c&3))&MK;r=r>>2|(u64)(3-(c&3))<<(2*K1-2);len+=c<4;if(i==q){q+=ST;if(len>=K1){u64 h=mix(min(f,r)),b=bits(h);if((pre[h>>44]&b)==b)return true;}}}return false;}
static const uint8_t* code(){static uint8_t t[256];memset(t,4,256);t['A']=t['a']=0;t['C']=t['c']=1;t['G']=t['g']=2;t['T']=t['t']=3;return t;}
// f63(index), f31(index) for every hit of the sequence s (codes 0-3, 4 = other)
template<class A,class B> static void each(const uint8_t*s,size_t n,A f63,B f31){
  const u64 M=(1ULL<<62)-1;u64 f=0,r=0;size_t len=0;
  for(size_t i=0;i<n;i++){uint8_t c=s[i];if(c>3){len=0;continue;}f=(f<<2|c)&M;r=r>>2|(u64)(3-c)<<60;if(++len<31)continue;u64 k=min(f,r);if(!maybe(k))continue;Slot&t=slot(k);if(t.key==~0ULL)continue;
    if(t.i31>=0)f31(t.i31);
    if(t.head>=0&&i>=46&&i+16<n){u128 a=0,b=0;bool ok=true;const uint8_t*p=s+i-46;for(int j=0;j<63;j++){if(p[j]>3){ok=false;break;}a=a<<2|p[j];}if(!ok)continue;for(int j=62;j>=0;j--)b=b<<2|(3-p[j]);u128 m=min(a,b);for(int32_t x=t.head;x>=0;x=nxt[x])if(K63[x]==m)f63(x);}}}
int main(int argc,char**argv){
  if(argc<6)die("usage in the header of the source");string mode=argv[1],pre=argv[3],out=argv[4];int th=atoi(argv[2]);const uint8_t*T=code();
  auto a=slurp<u64>(pre+".k63");K31=slurp<u64>(pre+".k31");flag=slurp<uint8_t>(pre+".flag",mode=="reads");size_t n63=a.size()/2;K63.resize(n63);nxt.assign(n63,-1);C63.assign(n63,0);C31.assign(K31.size(),0);if(mode=="reads"&&flag.size()!=K31.size())die("flags do not fit the 31-mers");
  u64 z=1024;while(z<2*(n63+K31.size())+16)z*=2;H.assign(z,Slot{~0ULL,-1,-1});HM=z-1;
  bool rd=mode=="reads";for(size_t i=0;i<K31.size();i++)if(!rd||flag[i]){put(K31[i]);if(rd)put1(K31[i]);slot(K31[i]).i31=i;}   // whole read sets: only the flagged 31-mers, no 63-mers
  for(size_t i=0;i<n63&&!rd;i++){u128 k=(u128)a[2*i]<<64|a[2*i+1];K63[i]=k;u64 c=(u64)(k>>32)&((1ULL<<62)-1);u64 r=0,x=c;for(int j=0;j<31;j++){r=r<<2|(3-(x&3));x>>=2;}c=min(c,r);put(c);Slot&s=slot(c);nxt[i]=s.head;s.head=i;}
  u64 nr=0,nb=0,nd=0;
  if(mode=="fasta"){for(int q=5;q<argc;q++){gzFile g=gzopen(argv[q],"rb");if(!g)die(string("cannot open ")+argv[q]);gzbuffer(g,1<<20);vector<uint8_t> s;vector<char> b(1<<20);bool head=false;int n;auto flush=[&]{if(s.size()){each(s.data(),s.size(),[&](int32_t i){C63[i]++;},[&](int32_t i){C31[i]++;});nb+=s.size();nr++;s.clear();}};
      while((n=gzread(g,b.data(),b.size()))>0)for(int i=0;i<n;i++){char c=b[i];if(c=='>'){flush();head=true;}else if(c=='\n')head=false;else if(!head&&c!='\r')s.push_back(T[(uint8_t)c]);}
      if(n<0)die(string("read error in ")+argv[q]);flush();gzclose(g);}
  }else if(mode=="reads"){htsFile*f=hts_open(argv[5],"r");if(!f)die(string("cannot open ")+argv[5]);if(argc>6&&hts_set_fai_filename(f,argv[6]))die("reference");
    hts_set_opt(f,CRAM_OPT_REQUIRED_FIELDS,SAM_FLAG|SAM_RNAME|SAM_POS|SAM_MAPQ|SAM_SEQ);if(th>1)hts_set_threads(f,th-1);
    sam_hdr_t*h=sam_hdr_read(f);if(!h)die("no header");bam1_t*b=bam_init1();FILE*o=fopen((out+".reads").c_str(),"w");if(!o)die("cannot write "+out);vector<uint8_t> s;vector<int32_t> h63,h31;int r;static const uint8_t N4[16]={4,0,1,4,2,4,4,4,3,4,4,4,4,4,4,4};static uint16_t N8[256];for(int i=0;i<256;i++)N8[i]=N4[i>>4]|N4[i&15]<<8;   // two bases per byte
    u64 np=0;
    while((r=sam_read1(f,h,b))>=0){uint16_t fl=b->core.flag;if(fl&0x900)continue;int n=b->core.l_qseq;if(!n)continue;nr++;nb+=n;s.resize(n+1);const uint8_t*q=bam_get_seq(b);for(int i=0;i<n;i+=2)memcpy(&s[i],&N8[q[i>>1]],2);if(!any(s.data(),n))continue;np++;h63.clear();h31.clear();
      each(s.data(),n,[&](int32_t i){h63.push_back(i);},[&](int32_t i){h31.push_back(i);});if(h63.empty()&&h31.empty())continue;
      sort(h63.begin(),h63.end());h63.erase(unique(h63.begin(),h63.end()),h63.end());for(int32_t i:h63)C63[i]++;sort(h31.begin(),h31.end());h31.erase(unique(h31.begin(),h31.end()),h31.end());int32_t w0=-1,w1=-1;for(int32_t i:h31){C31[i]++;if(flag[i]){if(w0<0)w0=i;w1=i;}}
      if(w0>=0){nd++;string y(n,'N');bool rv=fl&16;for(int i=0;i<n;i++){int j=rv?n-1-i:i;y[i]=s[j]>3?'N':"ACGT"[rv?3-s[j]:s[j]];}
        fprintf(o,"%d\t%s\t%ld\t%d\t%d\t%d\t%s\n",fl,b->core.tid<0?"*":sam_hdr_tid2name(h,b->core.tid),(long)b->core.pos,b->core.qual,w0,w1,y.c_str());}}
    if(r<-1)die(string("truncated or broken file ")+argv[5]);if(fclose(o))die("write error");hts_close(f);fprintf(stderr,"reads that pass the first filter: %lu of %lu\n",(unsigned long)np,(unsigned long)nr);
  }else die("unknown mode "+mode);
  for(auto&x:{make_pair(string(".c63"),&C63),make_pair(string(".c31"),&C31)}){FILE*o=fopen((out+x.first).c_str(),"wb");if(!o||(x.second->size()&&fwrite(x.second->data(),4,x.second->size(),o)!=x.second->size())||fclose(o))die("cannot write "+out+x.first);}
  fprintf(stderr,"%s %s: %zu syncmers, %zu 31-mers, %lu sequences, %lu bases, %lu reads written\n",mode.c_str(),out.c_str(),n63,K31.size(),(unsigned long)nr,(unsigned long)nb,(unsigned long)nd);return 0;}
