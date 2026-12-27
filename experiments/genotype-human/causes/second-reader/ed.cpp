// edit distance (global, unit costs) with furthest-reaching diagonals, stops above K. Input: n, n sequences, m, m index pairs, K. Output: one distance per pair (K+1 = above K)
#include <bits/stdc++.h>
using namespace std;
static int ed(const string&a,const string&b,int K){ int n=a.size(),m=b.size(); if(abs(n-m)>K) return K+1; int D=m-n; vector<int> f(2*K+3,-2),g(2*K+3,-2); int o=K+1;
  auto ext=[&](int k,int i){ while(i<n&&i+k<m&&a[i]==b[i+k]) i++; return i; };
  f[o]=ext(0,0); if(D==0&&f[o]==n) return 0;
  for(int s=1;s<=K;s++){ for(int k=-s;k<=s;k++){ int v=-2; if(k>-s+0&&k-1>=-(s-1)) v=max(v,f[o+k-1]); if(abs(k)<=s-1) v=max(v,f[o+k]+1); if(k+1<=s-1) v=max(v,f[o+k+1]+1);
      if(v<0){g[o+k]=-2;continue;} v=min(v,min(n,m-k)); if(v<0||v+k<0){g[o+k]=-2;continue;} g[o+k]=ext(k,v);} swap(f,g); if(abs(D)<=s&&f[o+D]>=n) return s; }
  return K+1; }
int main(){ ios::sync_with_stdio(0); cin.tie(0); int n,m,K; cin>>n; vector<string> s(n); for(auto&x:s) cin>>x; cin>>m>>K; while(m--){ int i,j; cin>>i>>j; cout<<ed(s[i],s[j],K)<<"\n"; } }
