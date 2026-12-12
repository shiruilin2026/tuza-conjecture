// Extend the order-ten enumeration to unions on exactly eleven vertices.
// No isomorphism rejection needed: repeated minimum-degree extensions are harmless.
// Build with c++ -std=c++17 -O3 fast11.cpp -o fast11
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <iomanip>
#include <ctime>
#include <cassert>
#include <fstream>
#include <cstdint>
#include <vector>
#include <map>
using namespace std;
using M=uint64_t;
using I=long long;
constexpr int N=11, E=55, R=165;
M bit(int i){return 1ULL<<i;}
int idx(M g){return __builtin_ctzll(g);}
int pop(M g){return __builtin_popcountll(g);}
M e(int a,int b){if(a>b)swap(a,b);return bit(b*(b-1)/2+a);}
M tri[R];int ntri;
unsigned endpoint_bits[E];
struct Book{M mask,base,sp;};
vector<Book> books;
vector<int> on[E],choices[E];
int selected[12],owner[E];
M graph;
int b;
I cheapRejected[12],scanned2,probe,probeReject,generated,scanned,filtered,nodes,allactive,feas,local5,local6,decomposed;
map<int,I> byb,allbyb;
void init(){
 for(int i=0;i<N;i++)for(int j=0;j<i;j++){
  endpoint_bits[idx(e(i,j))]=(1u<<i)|(1u<<j);
  for(int k=0;k<j;k++)tri[ntri++]=e(i,j)|e(i,k)|e(j,k);
  for(int u=0;u<N;++u)for(int v=0;v<u;++v){
   if(u==i||u==j||v==i||v==j)continue;
   M f=e(i,u)|e(i,v)|e(j,u)|e(j,v);
   int p=books.size();books.push_back({f|e(i,j),e(i,j),f});
   for(M g=books.back().mask;g;g&=g-1)on[idx(g)].push_back(p);
  }
 }
 assert(ntri==R);
}
bool cheap(M* t,int n,int left,M paid=0){
 int j=0;while(j<n&&(t[j]&paid))j++;
 if(j==n)return true;
 if(!left)return false;
 if(n-j<=left)return true;
 for(M g=t[j];g;g&=g-1)if(cheap(t+j+1,n-j-1,left-1,paid|(g&-g)))return true;
 return false;
}
bool validPair(int n,M* t,M* q,M* page){
 // Two disjoint residual triangles sharing a book need opposite pages somewhere.
 for(int i=0;i<n;++i)for(int j=0;j<i;++j)if((q[i]&q[j])&&!(t[i]&t[j])&&!((page[i]^page[j])&q[i]&q[j]))return false;
 return true;
}
int opt;
bool canBeat(M m,int need){
 if(need<=0)return true;
 if(pop(m)<need)return false;
 unsigned parity=0;
 for(M x=m;x;x&=x-1)parity^=endpoint_bits[idx(x)];
 if(pop(m)-pop(parity)/2<need)return false;
 int f=idx(m);
 for(int i=0;i<ntri;++i)if((tri[i]&bit(f))&&!(tri[i]&~m)&&canBeat(m^tri[i],need-3))return true;
 for(int i:choices[f])if(!(books[i].mask&~m)&&canBeat(m^books[i].mask,need-4))return true;
 return canBeat(m&(m-1),need);
}
void check(){
 ++decomposed;
 M sp=0,t[R],q[R],page[R],a[R],marks=0,un=0;
 for(int i=0;i<b;++i){
   auto &B=books[selected[i]];sp|=B.sp;
   unsigned tips=0;
   for(M x=B.sp;x;x&=x-1){owner[idx(x)]=i;tips|=endpoint_bits[idx(x)];}
   tips^=endpoint_bits[idx(B.base)];
   unsigned tip=tips&-tips;
   for(M x=B.sp;x;x&=x-1)if(endpoint_bits[idx(x)]&tip)marks|=x&-x;
 }
 int n=0;
 for(int i=0;i<ntri;++i)if(!(tri[i]&~sp)){
    M u=0,v=0;
    for(M x=tri[i];x;x&=x-1){M c=bit(owner[idx(x)]);u|=c;if((x&-x)&marks)v|=c;}
    if(pop(u)==3){t[n]=tri[i];q[n]=u;page[n++]=v;un|=u;}
 }
 if(pop(un)!=b)return;
 ++allactive;
 if(n<5 || !validPair(n,t,q,page))return;
 for(int i=0;i<n;++i){
    int r=0;for(int j=0;j<n;++j)if(q[i]&q[j])a[r++]=t[j];
    if(cheap(a,r,4))return;
 }
 ++feas;
 if(opt==0)opt=canBeat(graph,4*b+1)?-1:1;
 if(opt<0)return;
 bool six=true;
 for(int i=0;i<n;++i){
    int r=0;for(int j=0;j<n;++j)if(q[i]&q[j])a[r++]=t[j];
    if(cheap(a,r,5)){six=false;break;}
 }
 ++byb[b];
 if(six||local5<12){
    cout<<"mask "<<graph<<" b "<<b<<" minLocal "<<(six?">=6":"5")<<" books";
    for(int i=0;i<b;i++)cout<<" "<<books[selected[i]].mask;
    cout<<" H";for(int i=0;i<n;i++)cout<<" "<<t[i];cout<<endl;
 }
 if(six)++local6;else ++local5;
}
// Optional pruning via a witnessed packing of triangles.
// The sets of edges incident with any one edge have size nine.
M through[E][9];int deg[E];
void preparePruning(){
  for(int j=0;j<ntri;j++)for(M x=tri[j];x;x&=x-1){
    int i=idx(x);through[i][deg[i]++]=tri[j];
  }
}
bool beatPacking(M m,int need,int &budget){
 if(!need)return true;
 if(!budget||pop(m)<3*need)return false;
 --budget;
 M a=m;
 while(a){
   int i=idx(a);a&=a-1;
   M seen=0;
   for(M t:through[i])if(!(t&~m)){
     if(!seen){seen=t;continue;}
     if(budget&&beatPacking(m^t,need-1,budget))return true;
     if(!budget)return false;
   }
   if(seen&&budget&&beatPacking(m^seen,need-1,budget))return true;
   if(!budget)return false;
   m^=bit(i);
   if(pop(m)<3*need)break;
 }
 return false;
}
bool failedPair(int p){
 M sp=0,t[R],q[R],page[R],marks=0;
 for(int i=0;i<p;++i){
   auto &B=books[selected[i]];sp|=B.sp;unsigned tips=0;
   for(M x=B.sp;x;x&=x-1){owner[idx(x)]=i;tips|=endpoint_bits[idx(x)];}
   tips^=endpoint_bits[idx(B.base)];
   unsigned tip=tips&-tips;
   for(M x=B.sp;x;x&=x-1)if(endpoint_bits[idx(x)]&tip)marks|=x&-x;
 }
 int n=0;
 for(int i=0;i<ntri;++i)if(!(tri[i]&~sp)){
   M u=0,v=0;
   for(M x=tri[i];x;x&=x-1){M c=bit(owner[idx(x)]);u|=c;if((x&-x)&marks)v|=c;}
   if(pop(u)==3){t[n]=tri[i];q[n]=u;page[n++]=v;}
 }
 return !validPair(n,t,q,page);
}
void decompose(M m,int p){
 if(opt<0)return;
 if(b>=8&&p>=5&&p<b&&failedPair(p))return;
 if(b>=7&&p==3&&!probe){probe=1;int bud=1800;if(beatPacking(graph,(4*b)/3+1,bud)){opt=-1;++probeReject;return;}}

 if(!m){check();return;}
 ++nodes;
 int count=10000,j=0;
 for(M v=m;v;v&=v-1){
   int h=idx(v),q=0;
   for(int z:choices[h])if(!(books[z].mask&~m)&&++q>=count)break;
   if(q<count){count=q;j=h;if(!q)return;}
 }
 for(int z:choices[j])if(!(books[z].mask&~m)){
    selected[p]=z;decompose(m^books[z].mask,p+1);
 }
}
void process(M g){
 ++filtered;graph=g;b=pop(g)/5;opt=0;probe=0;
 if(b>=6){
     int bud=b<=7?20:100;
     if(beatPacking(g,(4*b)/3+1,bud)){++cheapRejected[b];++allbyb[b];return;}
 }++allbyb[b];
 for(M t=g;t;t&=t-1){
   int u=idx(t);auto &l=choices[u];l.clear();
   for(int z:on[u])if(!(books[z].mask&~g))l.push_back(z);
   if(l.empty())return;
 }
 decompose(g,0);
}
int main(int argc,char**argv){
 init();preparePruning();
 int low=argc>1?stoi(argv[1]):3,high=argc>2?stoi(argv[2]):11;
 ifstream in("graph.10");assert(in.good());
 M old;
 vector<unsigned> levels[11];
 for(unsigned i=0;i<1024;++i)levels[pop(i)].push_back(i);
 while(in>>old){
  ++scanned;
  if(argc>3&&scanned<=stoll(argv[3]))continue;
  if(argc>4&&scanned>stoll(argv[4]))continue;
  ++scanned2;
  if(scanned%100000==0||scanned%1000==0&&scanned>11990000)cerr<<"parent "<<scanned<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<" hits "<<probeReject<<" nodes "<<nodes<<endl;

  int m=pop(old);
  if(m+2>high*5||m+10<low*5)continue;
  unsigned adj[11]={};
  M untri=old;
  for(int i=0;i<10;++i)for(int j=0;j<i;++j)if(old&e(i,j)){adj[i]|=1u<<j;adj[j]|=1u<<i;}
  unsigned required=0;
  for(M v=untri;v;v&=v-1){
    unsigned p=endpoint_bits[idx(v)];if(!(adj[idx(p)]&adj[idx(p&(p-1))]))required|=p;
  }
  for(int t=max(2,low*5-m);t<=min(10,high*5-m);++t){
   if((m+t)%5)continue;
   unsigned req=required;
   for(int i=0;i<10;++i)if(pop(adj[i])<t){
      if(pop(adj[i])+1<t){req=1024;break;}
      req|=1u<<i;
   }
   if(pop(req)>t || req>1023)continue;
   for(unsigned s:levels[t]){
     if(req&~s)continue;
     ++generated;
     bool good=true;
     for(unsigned z=s;z;z&=z-1)if(!(adj[idx(z)]&s)){good=false;break;}
     if(good)process(old|(M(s)<<45));
   }
  }
  if(scanned%500000==0)cerr<<scanned<<" kept "<<filtered<<" nodes "<<nodes<<" candidates "<<feas<<" local5 "<<local5<<" local6 "<<local6<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
 assert(scanned==12005168);
 cout<<"orders 11, b "<<low<<".."<<high<<" parents "<<scanned<<" used "<<scanned2<<" gen "<<generated<<" filtered "<<filtered<<" nodes "<<nodes<<" decomps "<<decomposed<<" active "<<allactive<<" candidates "<<feas<<" local5 "<<local5<<" local6 "<<local6<<endl;
 for(auto [k,v]:allbyb)cout<<"b "<<k<<" masks "<<v<<" skipped "<<cheapRejected[k]<<" passes "<<byb[k]<<endl;
}
