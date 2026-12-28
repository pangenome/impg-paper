// Bases of reads on the nodes of a region graph, counted in four ways from the same alignments. SAM of bwa mem -p -h 10000 -c 500 on the path sequences (stdin), graph as argument.
// Second argument (optional): file for the best alignment of every read (name, path, start, end, clipped bases and differences, start and end with the clipped ends, score), used by whyreads_align.py.
// Columns: node, 1 reads without any difference (best alignment), 2 best alignment of every read, 3 best and supplementary alignments, 4 the rule of the graph inputs (gfainject 0.2.1 --alt-hits 10000 keeps the hits of the XA tag with no more differences than the best one,
// gafpack --weight-queries and impg project --weight-queries give weight 1 to every distinct pair (start, end) of a read, shared by its records). stderr: records and distinct pairs per read, for reads aligned end to end and for clipped reads.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <map>
#include <algorithm>
#include <iostream>
using namespace std; using S=string;
struct Rec{int p; long a,b; int qs,qe; int cls;};
int main(int c,char**v){
  ios::sync_with_stdio(false); unordered_map<S,int> nd,pi; vector<S> nn; vector<long> nl; vector<vector<int>> P; vector<vector<double>> D[4]; vector<long> pl; vector<S> pn; vector<S> ps;
  FILE*f=fopen(v[1],"r"); char*l=0; size_t z=0; if(!f){fprintf(stderr,"cannot open %s\n",v[1]);return 1;}
  while(getline(&l,&z,f)>0){ if(l[0]=='S'){char*a=strtok(l+2,"\t"),*b=strtok(0,"\t\n"); nd[a]=nn.size(); nn.push_back(a); nl.push_back(strlen(b));} else if(l[0]=='P'){char*a=strtok(l+2,"\t"),*b=strtok(0,"\t"); pn.push_back(a); ps.push_back(b);} } fclose(f);
  for(size_t i=0;i<pn.size();i++){ pi[pn[i]]=i; vector<int> w; long n=0; size_t a=0; S&s=ps[i]; while(a<s.size()){size_t b=s.find(',',a); if(b==S::npos)b=s.size(); auto it=nd.find(s.substr(a,b-a-1)); if(it==nd.end()){fprintf(stderr,"path step without a node\n");return 1;} w.push_back(it->second); n+=nl[it->second]; a=b+1;} P.push_back(w); pl.push_back(n); for(int k=0;k<4;k++)D[k].push_back(vector<double>(n+1,0)); }
  FILE*bf=c>2?fopen(v[2],"w"):0;
  S line,cur; vector<Rec> R; long reads=0,clip=0,recF=0,recC=0,intF=0,intC=0,unm=0,bad=0; double baseF=0,baseC=0,gF=0,gC=0; bool rclip=false,primary=false;
  auto cig=[](const char*s,int&qs,int&qe,long&sp,bool&cl){ qs=0;qe=0;sp=0;cl=false; bool m=false; long n=0; for(;*s;s++){ if(*s>='0'&&*s<='9'){n=n*10+*s-'0';continue;} switch(*s){case 'S':case 'H': cl=true; if(!m)qs+=n; break; case 'M':case '=':case 'X': m=true; qe+=n; sp+=n; break; case 'D':case 'N': sp+=n; break; case 'I': m=true; qe+=n; break;} n=0;} qe+=qs; };
  auto add=[&](int k,Rec&r,double w){ if(r.a<0||r.b>pl[r.p]){bad++;return;} D[k][r.p][r.a]+=w; D[k][r.p][r.b]-=w; };
  auto flush=[&](){ if(R.empty())return; map<pair<int,int>,int> n; for(auto&r:R)n[{r.qs,r.qe}]++; for(auto&r:R){ double w=1.0/n[{r.qs,r.qe}]; add(3,r,w); if(r.cls&1)add(1,r,1); if(r.cls&3)add(2,r,1); if(r.cls&4)add(0,r,1); if(r.cls&1){(rclip?baseC:baseF)+=r.b-r.a;} (rclip?gC:gF)+=w*(r.b-r.a);} reads++; if(rclip){clip++;recC+=R.size();intC+=n.size();}else{recF+=R.size();intF+=n.size();} R.clear(); };
  while(getline(cin,line)){ if(line[0]=='@')continue; vector<char*> F; char*s=&line[0]; F.push_back(s); for(;*s;s++)if(*s=='\t'){*s=0;F.push_back(s+1);} int g=atoi(F[1]); S key=S(F[0])+(g&64?"/1":g&128?"/2":""); if(key!=cur){flush();cur=key;rclip=false;}
    if(g&4){unm++;continue;} if(g&0x100)continue; int nm=-1,as=-1; char*xa=0; for(size_t i=11;i<F.size();i++){if(!strncmp(F[i],"NM:i:",5))nm=atoi(F[i]+5); else if(!strncmp(F[i],"AS:i:",5))as=atoi(F[i]+5); else if(!strncmp(F[i],"XA:Z:",5))xa=F[i]+5;}
    Rec r; bool cl; long sp; auto it=pi.find(F[2]); if(it==pi.end()){fprintf(stderr,"alignment to an unknown path\n");return 1;} r.p=it->second; cig(F[5],r.qs,r.qe,sp,cl); r.a=atol(F[3])-1; r.b=r.a+sp; bool sup=g&0x800; r.cls=(sup?2:1)|(!sup&&nm==0&&!cl?4:0); if(!sup)rclip=cl; R.push_back(r);
    if(bf&&!sup){ long l0=0,l1=0,n=0; bool fst=true; for(const char*q=F[5];*q;q++){ if(*q>='0'&&*q<='9'){n=n*10+*q-'0';continue;} if(*q=='S'){if(fst)l0=n; else l1=n;} fst=false; n=0; } fprintf(bf,"%s\t%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%d\n",key.c_str(),F[2],r.a,r.b,l0+l1+nm,r.a-l0,r.b+l1,as); }
    if(xa&&nm>=0){ vector<pair<int,Rec>> H; char*q=xa; while(*q){ char*e=strchr(q,';'); if(!e)break; *e=0; char*c1=strchr(q,','); while(c1){ char*t=strchr(c1+1,','); char*t2=t?strchr(t+1,','):0; if(t2&&!strchr(t2+1,','))break; c1=t; } // last three fields: position, CIGAR, NM
        char*t=strchr(c1+1,','),*t2=strchr(t+1,','); *c1=*t=*t2=0; Rec h; auto i2=pi.find(q); if(i2==pi.end()){fprintf(stderr,"hit on an unknown path\n");return 1;} h.p=i2->second; long po=labs(atol(c1+1)); bool c2; cig(t+1,h.qs,h.qe,sp,c2); h.a=po-1; h.b=h.a+sp; h.cls=0; int m=atoi(t2+1); if(m<=nm)H.push_back({m,h}); q=e+1; }
      stable_sort(H.begin(),H.end(),[](auto&a,auto&b){return a.first<b.first;}); if(H.size()>10000)H.resize(10000); for(auto&h:H)R.push_back(h.second); } }
  flush(); if(bf&&fclose(bf)){fprintf(stderr,"cannot write the best alignments\n");return 1;} vector<vector<double>> O(4,vector<double>(nn.size(),0));
  for(int k=0;k<4;k++)for(size_t i=0;i<P.size();i++){ double x=0; long p=0; for(int n:P[i]){ double t=0; for(long j=0;j<nl[n];j++){x+=D[k][i][p+j]; t+=x;} p+=nl[n]; O[k][n]+=t; } }
  for(size_t i=0;i<nn.size();i++)printf("%s\t%.3f\t%.3f\t%.3f\t%.3f\n",nn[i].c_str(),O[0][i],O[1][i],O[2][i],O[3][i]);
  fprintf(stderr,"COUNT %ld %ld %ld %ld %ld %ld %ld %ld %.0f %.0f %.0f %.0f\n",reads,clip,recF,intF,recC,intC,unm,bad,baseF,gF,baseC,gC); return 0; }
