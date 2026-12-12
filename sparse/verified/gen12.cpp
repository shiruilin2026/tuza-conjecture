// Order 12 extension of reduce_jointgen.cpp. Edges require 66 bits.
// c++ -std=c++17 -O3 gen12.cpp -o gen12
// ./gen12 12 > rows12.txt
// Bit (v*(v-1)/2+u) encodes the edge uv, 0 <= u < v < n.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using Mask=__uint128_t;
static constexpr int N=12;
inline int countbits(unsigned x){return __builtin_popcount(x);}
inline int first(unsigned x){return __builtin_ctz(x);}
inline Mask edge(int a,int b){if(a>b)swap(a,b);return Mask(1)<<(b*(b-1)/2+a);}
struct Canon {
 int n;
 unsigned adj[N];
 using Part=array<unsigned,N>;
 // Split each cell by its vector of neighbour counts in all cells.
 void refine(Part &c,int &k) const {
  while(k<n){
   Part d={};int j=0;
   for(int h=0;h<k;h++){
    unsigned V=c[h];
    if(!(V&(V-1))){d[j++]=V;continue;}
    pair<Mask,int> buf[N];int m=0;
    for(unsigned U=V;U;U&=U-1){
     int v=first(U); Mask a=0;
     for(int t=0;t<k;t++)a=(a<<4)+countbits(adj[v]&c[t]);
     buf[m++]={a,v};
    }
    sort(buf,buf+m);
    for(int z=0;z<m;z++){
     if(!z || buf[z-1].first!=buf[z].first)j++;
     d[j-1]|=1u<<buf[z].second;
    }
   }
   if(j==k)break;
   k=j;c=d;
  }
 }
 Mask rec(Part c,int k)const{
  refine(c,k);
  if(k==n){
   Mask r=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(adj[first(c[i])]&c[j])r|=edge(i,j);
   return r;
  }
  int h=-1,best=N+1;
  for(int j=0;j<k;j++){int sz=countbits(c[j]);if(sz>=2 && sz<best)best=sz,h=j;}
  Part d=c;for(int j=k-1;j>h;j--)d[j+1]=c[j];
  Mask res=~Mask(0); unsigned tried=0;
  for(unsigned u=c[h];u;u&=u-1){
   int v=first(u);bool twin=false;
   for(unsigned w=tried;w;w&=w-1){
    int a=first(w);
    if(!((adj[v]^adj[a])&~((1u<<v)|(1u<<a)))){twin=true;break;}
   }
   if(twin)continue;
   tried|=1u<<v;
   d[h]=1u<<v;d[h+1]=c[h]^d[h];
   res=min(res,rec(d,k+1));
  }
  return res;
 }
 Mask operator()()const{Part c={};c[0]=(1u<<n)-1;return rec(c,1);}
 void init(int size,Mask m){n=size;fill(adj,adj+n,0);for(int v=1;v<n;v++)for(int u=0;u<v;u++)if(m&edge(u,v))adj[u]|=1u<<v,adj[v]|=1u<<u;}
};
int Z[N];
int pop(int x){return __builtin_popcount(x);}
int mat[1<<N];
bool good(int n) {
 const int T=1<<n;
 for(int S=1;S<T;S++){
  int x=__builtin_ctz(S),U=S^(1<<x);
  mat[S]=mat[U];
  for(int y=Z[x]&U;y;y&=y-1)mat[S]=max(mat[S],1+mat[U^(y&-y)]);
 }
 for(int U=1;U<T;U++){
   int k=n-pop(U),K=0;
   if(k>mat[T-1])continue;
   bool fail=false;
   for(int i=U;i;i&=i-1){
      int q=Z[__builtin_ctz(i)]&U;
      if(q&(q-1)){fail=true;break;}
      K|=q;
   }
   if(!fail&&pop(K)/2+mat[T-1-K]>=k)return true;
 }
 return false;
}
int main(int argc,char**argv){
 int M=argc>1?stoi(argv[1]):12;
 assert(1<=M && M<=N);
 vector<Mask> prior={0};
 for(int n=1;n<=M;n++){
  vector<Mask> current;
  for(Mask m:prior){
   Canon old{};old.init(n,m);
   int deg[N]={},mn=n;
   for(int i=0;i<n-1;i++)mn=min(mn,deg[i]=countbits(old.adj[i]));
   for(unsigned s=0;s<(1u<<(n-1));s++){
    int x=countbits(s);if(x>mn+1)continue;
    bool ok=true;
    for(int i=0;i<n-1;i++)if(deg[i]+int((s>>i)&1)<x){ok=false;break;}
    for(unsigned y=s;y;y&=y-1)if(old.adj[first(y)]&s)ok=false;
    if(!ok)continue;
    Canon a=old;
    a.adj[n-1]=s;for(unsigned b=s;b;b&=b-1)a.adj[first(b)]|=1u<<(n-1);
    current.push_back(a());
   }
  }
  sort(current.begin(),current.end());current.erase(unique(current.begin(),current.end()),current.end());


  int all=0,hard=0;
  for(Mask m:current){
     Canon c{};c.init(n,m);bool low=false;
     for(int x=0;x<n;x++){
       Z[x]=c.adj[x];
       if(pop(Z[x])<2)low=true;
     }
     if(low)continue;
     all++;
     if(!good(n)){
       hard++;cout<<n<<" "<<uint64_t(m>>64)<<" "<<uint64_t(m)<<" ";for(int i=0;i<n;i++)cout<<pop(Z[i]);cout<<endl;
     }
  }
  cerr<<n<<" triangle-free="<<current.size()<<" min2="<<all<<" noWKE="<<hard<<endl;
  prior.swap(current);
 }
}
