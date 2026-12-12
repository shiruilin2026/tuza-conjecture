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
using Mask=__uint128_t;
static constexpr int N=18;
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
// Finite cases for the multiplicity-four lemma. Two modes:
//   ./links 4 : all factor-critical graphs on 5,7,9,11 vertices, maximum degree <=4.
//   ./links 3 : triangle-free H on 17 vertices of degrees 4,3,...,3.
// All graphs are generated with one representative up to isomorphism.
// Only for H_17 can there be redundant extensions via the four neighbors.
using U=unsigned;
inline U bit(int v){return 1u<<v;}
long long tested,tc,fc,nogood,needs,rare;
bool stable(const Canon&g,U a,int target){
 if(target<=0)return true;
 while(countbits(a)>=target){
  int i=first(a);a^=bit(i);
  if(stable(g,a&~g.adj[i],target-1))return true;
 }
 return false;
}
bool perfect(const Canon&g,U a){
 if(!a)return true;
 int i=first(a); a^=bit(i);
 for(U z=g.adj[i]&a;z;z&=z-1)if(perfect(g,a^bit(first(z))))return true;
 return false;
}
bool can(Canon&g,U a,int tries){
 if(!a){
  U all=bit(g.n)-1;
  if(stable(g,all,(g.n+4)/3))return true;
  if(!tries)return false;
  // A single triangle away from M. We only use an actual independent set of
  // H minus the three triangle edges, so the positive witness is sufficient.
  for(int i=0;i<g.n;i++)for(U jx=g.adj[i]&(all<<i);jx;jx&=jx-1){
    int j=first(jx);
    for(U kx=g.adj[i]&g.adj[j]&(all<<j);kx;kx&=kx-1){
     int k=first(kx);Canon h=g;
     h.adj[i]^=bit(j)|bit(k);h.adj[j]^=bit(i)|bit(k);h.adj[k]^=bit(i)|bit(j);
     if(stable(h,all,(g.n+6)/3))return true;
    }
  }
  return false;
 }
 int i=first(a);a^=bit(i);
 for(U z=g.adj[i]&a;z;z&=z-1){
  int j=first(z); g.adj[i]^=bit(j);g.adj[j]^=bit(i);
  bool ok=can(g,a^bit(j),tries);
  g.adj[i]^=bit(j);g.adj[j]^=bit(i);
  if(ok)return true;
 }
 return false;
}
void small(Canon&g){
 unsigned all=bit(g.n)-1;U seen=1,last;
 do{last=seen;for(U t=seen;t;t&=t-1)seen|=g.adj[first(t)];}while(seen!=last);
 if(seen!=all)return;
 for(int i=0;i<g.n;i++)if(countbits(g.adj[i])<2||!perfect(g,all^bit(i)))return;
 ++fc;
 for(int d=0;d<=1;d++){
   for(int i=0;i<g.n;i++)if(can(g,all^bit(i),d))return;
   if(!d)++needs;
 }
 cout<<"FAIL n="<<g.n<<" graph="<<(long long)g()<<endl;++nogood;
}
void grow(Canon&g,int rem,int z,int start){
 if(z==16){
   ++tested;assert(rem==0);
   if(!stable(g,bit(17)-1,7)){
     ++rare;
     if(rare<=10){cout<<"exception H17";for(int i=0;i<17;i++)cout<<" "<<g.adj[i];cout<<endl;}
   }
   return;
 }
 int i=first(rem);
 for(U b=rem&~(g.adj[i]|(bit(i+1)-1))&( ~0u<<start );b;b&=b-1){
   int j=first(b);unsigned next=rem;
   g.adj[i]|=bit(z);g.adj[j]|=bit(z);g.adj[z]=bit(i)|bit(j)|bit(16);
   if(countbits(g.adj[i])==3)next^=bit(i);
   if(countbits(g.adj[j])==3)next^=bit(j);
   grow(g,next,z+1,((next&bit(i))?j:0));
   g.adj[i]^=bit(z);g.adj[j]^=bit(z);g.adj[z]=0;
 }
}
void big(Canon g){
 U rem=0;int tot=0;
 for(int i=0;i<12;i++){int d=countbits(g.adj[i]);tot+=d;if(d<3)rem|=bit(i);}
 if(tot!=28||stable(g,bit(12)-1,6))return;
 ++tc;g.n=17;g.adj[16]=bit(12)|bit(13)|bit(14)|bit(15);
 grow(g,rem,12,0);
}
int main(int argc,char**argv){
 assert(argc==2);int D=stoi(argv[1]);assert(D==3||D==4);
 int M=D==3?12:11;
 vector<Mask> prior={0};
 for(int n=1;n<=M;n++){
  vector<Mask> current;long long generated=0;
  for(Mask m:prior){
   Canon old{};old.init(n,m);
   int deg[N]={},mn=n;
   for(int i=0;i<n-1;i++)mn=min(mn,deg[i]=countbits(old.adj[i]));
   for(unsigned s=0;s<(1u<<(n-1));s++){
    int x=countbits(s);if(x>mn+1||x>D)continue;
    bool ok=true;
    for(int i=0;i<n-1;i++){
      int d=deg[i]+int((s>>i)&1);
      if(d<x||d>D||(D==3&&(s&bit(i))&&(s&old.adj[i]))){ok=false;break;}
    }
    if(!ok)continue;
    Canon a=old;
    a.adj[n-1]=s;for(unsigned b=s;b;b&=b-1)a.adj[first(b)]|=1u<<(n-1);
    current.push_back(a());generated++;
   }
  }
  sort(current.begin(),current.end());current.erase(unique(current.begin(),current.end()),current.end());
  prior.swap(current);
  cout<<"n="<<n<<" generated="<<generated<<" unlabelled="<<prior.size();
  tested=tc=fc=nogood=needs=rare=0;
  if(D==4&&n%2&&n>=5){
   for(Mask m:prior){Canon g{};g.init(n,m);small(g);}
   cout<<" factor-critical="<<fc<<" need_triangle="<<needs<<" failures="<<nogood;
   if(nogood)return 1;
  }
  if(D==3&&n==12){
   for(Mask m:prior){Canon g{};g.init(n,m);big(g);}
   cout<<" cores="<<tc<<" extensions="<<tested<<" exceptions="<<rare;
  }
  cout<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
}
