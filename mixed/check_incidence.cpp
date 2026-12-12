// 2026-12-12. Direct enumeration of small systems of cones.
// c++ -std=c++17 -O3 check_incidence.cpp -o check_incidence && ./check_incidence
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using M=uint64_t;
#ifndef RIM_ORDER
#define RIM_ORDER 5
#endif
#ifndef MAX_CENTERS
#define MAX_CENTERS 4
#endif
constexpr int N=RIM_ORDER, NE=N*(N-1)/2, L=MAX_CENTERS;
static_assert(N>=2 && N<=7 && L>=1 && NE+N*L<64 && (N*N/4)*L<64);
static constexpr M rim_mask=(1ULL<<NE)-1;
static inline int pc(M x){return __builtin_popcountll(x);}
static inline int idx(M x){return __builtin_ctzll(x);}
static inline M low(M x){return x&-x;}
static inline M bit(int i){return M(1)<<i;}
static inline M rim(int x,int y){if(x>y)swap(x,y);return bit(y*(y-1)/2+x);}
static inline M spoke(int i,int x){return bit(NE+N*i+x);}
static M induced[1<<N],endpoint_bits[NE];
struct T { M all, edge, spokes; int color;};
struct Counter {
 M stars=0, starsets=0, actualJ=0, systems=0, forests=0, borderline=0, complex=0, local=0,
  mincovers=0, examined=0, tests=0, exchanges=0, costly=0, tight=0, worst=0;
};
struct Cone {
 int n,h,beta;
 bool local=true;
 vector<M> layers;
 vector<T> tri;
 vector<M> covers, packings;
 Counter &cnt;
 Cone(vector<M> z,Counter& c):n((int)z.size()),layers(z),cnt(c){
  for(int i=0;i<n;i++)for(M t=layers[i];t;t&=t-1){
   M xy=endpoint_bits[idx(t)],s=spoke(i,idx(xy))|spoke(i,idx(xy^low(xy)));
   tri.push_back({s|low(t),low(t),s,i});
  }
 }
 void classify(){
  int group[L]={};iota(group,group+n,0);
  int excess=0;
  for(int k=0;k<NE;k++){
   int count=0,base=-1;
   for(int i=0;i<n;i++)if(layers[i]&bit(k)){
    count++;
    if(base<0)base=group[i];
    else{
     int v=group[i];
     for(int j=0;j<n;j++)if(group[j]==v)group[j]=base;
    }
   }
   if(count)excess+=count-1;
  }
  h=(int)set<int>(group,group+n).size();
  beta=excess-n+h;
  assert(beta>=0);
  for(int i=0;i<n;i++)for(int x=0;x<N;x++){
   int neighbors=0;
   for(int j=0;j<n;j++)if(i!=j){
    bool shares=false;
    for(M g=layers[i]&layers[j];g;g&=g-1)if(endpoint_bits[idx(g)]&bit(x))shares=true;
    neighbors+=shares;
   }
   if(neighbors>1)local=false;
  }
 }
 void cover_dfs(M c,M forbidden){
  // If an already chosen edge has no remaining private witness, abandon.
  M witnesses=0,branch=0;int best=4;
  for(auto t:tri){
   M s=t.all&c;
   if(pc(s)==1)witnesses|=s;
   if(s)continue;
   M z=t.all&~forbidden;
   if(!z)return;
   if(pc(z)<best){best=pc(z);branch=z;}
  }
  if(witnesses!=c)return;
  if(!branch){covers.push_back(c);return;}
  for(M z=branch;z;z&=z-1){
   M e=low(z);cover_dfs(c|e,forbidden);forbidden|=e;
  }
 }
 void pack_dfs(int start,M used,M selected){
  // Every lex-optimal packing is maximal.
  bool maximal=true;
  for(int k=0;k<(int)tri.size();k++)if(!(tri[k].all&used)){
   maximal=false;
   if(k>=start)pack_dfs(k+1,used|tri[k].all,selected|bit(k));
  }
  if(maximal)packings.push_back(selected);
 }
 void check_exchange(M packing,M cover,M priv,int q){
  M paid=0,used=0;int saves=0;
  for(M z=packing;z;z&=z-1){auto t=tri[idx(z)];paid|=t.spokes;used|=t.all;}
  cnt.exchanges++;
  for(M z=packing;z;z&=z-1){
   T t=tri[idx(z)];
   for(int j=0;j<(int)tri.size();j++){
    auto a=tri[j];
    if(a.edge!=t.edge||a.color==t.color||(a.spokes&used))continue;
    paid|=t.edge;
    if((priv&low(z))&&!(priv&bit(j))){
     cnt.costly++;
     M candidates=0;
     for(M xy=endpoint_bits[idx(t.edge)];xy;xy&=xy-1){
      int x=idx(xy);
      if(!(spoke(t.color,x)&cover)&&(spoke(a.color,x)&cover))
       candidates|=spoke(t.color,x);
     }
     assert(candidates);paid&=~low(candidates);
    }else{paid&=~t.spokes;saves++;}
    break;
   }
  }
  assert(pc(paid)==2*q-saves);
  for(auto t:tri)assert(t.all&paid);
 }
 pair<int,int> check_stars(M packing){
  M used=0, rims=0;
  const M allspokes=(bit(NE+n*N)-1)&~rim_mask;
  for(M u=packing;u;u&=u-1)used|=tri[idx(u)].all;
  rims=used&rim_mask;
  M marked=allspokes&~used, old=0;
  M D=0, J=0;
  while(old!=marked){
   old=marked;
   for(M u=packing;u;u&=u-1){
    auto t=tri[idx(u)];M xy=endpoint_bits[idx(t.edge)];
    for(int j=0;j<n;j++)if(j!=t.color && (layers[j]&t.edge)){
     for(M a=xy;a;a&=a-1){
      int x=idx(a),y=idx(xy^low(a));
      if((marked&spoke(j,x)) && !(used&spoke(j,y)))marked|=spoke(t.color,x);
     }
    }
   }
  }
  for(M u=packing;u;u&=u-1){
   auto t=tri[idx(u)]; M xy=endpoint_bits[idx(t.edge)];
   for(int j=0;j<n;j++)if(j!=t.color && (layers[j]&t.edge)){
    M z=xy<<(NE+j*N);
    if(!(z&used))D|=t.edge;
    if(!(t.spokes&marked)&&!(z&~marked))J|=t.edge;
   }
  }
  assert(!(D&J));
  if(n<=3)assert(!J);
  int correction=pc(D);
  cnt.stars++;cnt.actualJ+=(J!=0);
  for(M X=0;X<bit(N);X++){
   M selected=0;
   for(int i=0;i<n;i++)selected|=X<<(NE+i*N);
   M released=marked&selected&used;
   M paid=(used&allspokes&~released)|(D&induced[bit(N)-1-X])|(J&induced[X]);
   for(M u=packing;u;u&=u-1){
    auto t=tri[idx(u)];if(t.spokes&released)paid|=t.edge;
   }
   int c=pc(D&induced[bit(N)-1-X])-pc(D&induced[X])+pc(J&induced[X]);
   assert(pc(paid)<=2*pc(rims)+c);
   correction=min(correction,c);
   for(auto t:tri)assert(t.all&paid);
   cnt.starsets++;
  }
  return {pc(D),correction};
 }
 void check(){
  classify();
  cnt.systems++;cnt.forests+=beta==0;cnt.borderline+=beta==h;
  cnt.complex+=beta>h;cnt.local+=local;
  cover_dfs(0,0);pack_dfs(0,0,0);
  int p=0;
  for(M u:packings)p=max(p,pc(u));
  // Among maximum packings maximizing |D|, even the worst minimum correction must be nonpositive.
  pair<int,int> worst={-1,0};
  for(M u:packings)if(pc(u)==p)worst=max(worst,check_stars(u));
  assert(worst.first>=0);
  int load=0;
  for(int x=0;x<N;x++){
   int k=0;
   for(auto e:layers)k+=bool(e&~induced[bit(N)-1-bit(x)]);
   load=max(load,k);
  }
  if(load<=4)assert(worst.second<=0);
  int tau=100,fewest=100;
  for(M c:covers){
   if(pc(c)<tau){tau=pc(c);fewest=100;}
   if(pc(c)==tau)fewest=min(fewest,pc(c&rim_mask));
  }
  assert(tau<100&&!packings.empty());
  for(M c:covers){
   if(n>2 && pc(c)!=tau)continue;
   cnt.examined++;
   M priv=0;
   for(int j=0;j<(int)tri.size();j++)if(pc(c&tri[j].all)==1)priv|=bit(j);
   int best=-1;
   auto value=[&](M p){return 64*pc(p&priv)+pc(p);};
   for(M p:packings)best=max(best,value(p));
   int q=best%64;
   if(pc(c)==tau){
    cnt.mincovers++;
    assert(2*q>=tau+h-beta);
    cnt.tight+=2*q==tau+h-beta;
    cnt.worst+=2*q<=tau;
   }
   if(n<=2||(local&&pc(c&rim_mask)==fewest)){
    assert(2*q>=tau);
    cnt.tests++;
    for(M p:packings)if(value(p)==best)check_exchange(p,c,priv,q);
   }
  }
 }
};
static bool canonical(M g){
 int p[N];iota(p,p+N,0);
 do {
  M alt=0;
  for(M u=g;u;u&=u-1){
   M xy=endpoint_bits[idx(u)];
   alt|=rim(p[idx(xy)],p[idx(xy^low(xy))]);
  }
  if(alt<g)return false;
 }while(next_permutation(p,p+N));
 return true;
}
int main(){
 for(int i=0;i<N;i++)for(int j=0;j<i;j++){
  M e=rim(i,j),xy=bit(i)|bit(j); endpoint_bits[idx(e)]=xy;
  for(M v=1;v<bit(N);v++)if(!(xy&~v))induced[v]|=e;
 }
 Counter counts[L+1];
 for(M g=1;g<=rim_mask;g++){
  bool good=true;
  for(M s=1;s<bit(N);s++)if(pc(s)==3&&!(induced[s]&~g))good=false;
  if(!good||!canonical(g))continue;
  set<M> pool;
  for(M x:induced)if(g&x)pool.insert(g&x);
  vector<M> layers;
  auto choose=[&](auto&& self,M total,M lower)->void{
   if(total==g)Cone(layers,counts[layers.size()]).check();
   if(layers.size()>=L)return;
   for(auto e:pool)if(e>=lower){
    layers.push_back(e);self(self,e|total,e);layers.pop_back();
   }
  };
  choose(choose,0,0);
 }
 for(int n=1;n<=L;n++){
  auto &t=counts[n];
  cout<<"centers "<<n<<" systems "<<t.systems<<" forests "<<t.forests
      <<" beta=h "<<t.borderline<<" beta>h "<<t.complex
      <<" local "<<t.local<<" minimum covers "<<t.mincovers
      <<" covers examined "<<t.examined<<" equality in cycle bound "<<t.tight
      <<" 2q<=tau "<<t.worst<<" covers in pair test "<<t.tests
      <<" optimal packings tested "<<t.exchanges<<" costly moves "<<t.costly<<" star packings "<<t.stars<<" J nonempty "<<t.actualJ<<" sets "<<t.starsets<<endl;
 }
}
