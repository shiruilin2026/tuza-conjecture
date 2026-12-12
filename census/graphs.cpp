// Unlabelled simple graphs by minimum-degree extension.
// c++ -std=c++17 -O3 graphs.cpp -o graphs
// ./graphs 9 graph   writes graph.1 through graph.9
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
using Mask=uint64_t;
static constexpr int N=11;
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
int main(int argc,char**argv){
 int M=argc>1?stoi(argv[1]):9;
 string prefix=argc>2?argv[2]:"graph";
 assert(1<=M && M<=10);
 size_t known[]={1,1,2,4,11,34,156,1044,12346,274668,12005168};
 vector<Mask> prior={0};double start=double(clock())/CLOCKS_PER_SEC;
 for(int n=1;n<=M;n++){
  vector<Mask> current;long long generated=0;
  for(Mask m:prior){
   Canon old{};old.init(n,m);
   int deg[N]={},mn=n;
   for(int i=0;i<n-1;i++)mn=min(mn,deg[i]=countbits(old.adj[i]));
   for(unsigned s=0;s<(1u<<(n-1));s++){
    int x=countbits(s);if(x>mn+1)continue;
    bool ok=true;
    for(int i=0;i<n-1;i++)if(deg[i]+int((s>>i)&1)<x){ok=false;break;}
    if(!ok)continue;
    Canon a=old;
    a.adj[n-1]=s;for(unsigned b=s;b;b&=b-1)a.adj[first(b)]|=1u<<(n-1);
    current.push_back(a());generated++;
   }
  }
  sort(current.begin(),current.end());current.erase(unique(current.begin(),current.end()),current.end());
  assert(current.size()==known[n]);
  ofstream out(prefix+"."+to_string(n));
  for(auto g:current)out<<g<<'\n';
  if(!out.good())return 2;
  cerr<<n<<" candidates="<<generated<<" unlabelled="<<current.size()<<" CPU_seconds="<<double(clock())/CLOCKS_PER_SEC-start<<endl;
  prior.swap(current);
 }
}
