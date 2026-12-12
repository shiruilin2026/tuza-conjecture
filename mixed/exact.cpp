// Triangle packing and covering by two independent exact recursions.
// c++ -std=c++17 -O3 exact.cpp -o exact
// ./exact 9 graph   (inputs from graphs.cpp)
#include <iostream>
#include <fstream>
#include <cstdint>
#include <algorithm>
#include <cassert>
#include <ctime>
#include <vector>
#include <string>
#include <map>
#include <array>
using namespace std;
using M=uint64_t;
inline int idx(M m){return __builtin_ctzll(m);}
inline int pop(M m){return __builtin_popcountll(m);}
inline M bit(int p){return M(1)<<p;}
inline M edge(int a,int b){if(a>b)swap(a,b);return bit(b*(b-1)/2+a);}
constexpr int E=45,SZ=(1<<22);
struct Entry{M key;int val;};
static Entry pCache[SZ],tCache[SZ];
static inline Entry& findEntry(Entry *a,M k){return a[(k*0x9e3779b97f4a7c15ull)>>(64-22)];}
static M triangles[120],edges[E][8];
static int nt,ne[E];
void init(int n){
 nt=0;fill(ne,ne+E,0);
 for(int c=0;c<n;c++)for(int b=0;b<c;b++)for(int a=0;a<b;a++){
  M t=edge(a,b)|edge(a,c)|edge(b,c);triangles[nt++]=t;
  for(M u=t;u;u&=u-1){int i=idx(u);edges[i][ne[i]++]=t;}
 }
}
struct Family{
 M uni=0; unsigned char deg[E]={}; M tr[120];int len=0;
 Family(M m){
  for(int i=0;i<nt;i++){
   M f=triangles[i];if(f&~m)continue;
   tr[len++]=f;uni|=f;
   for(M u=f;u;u&=u-1)deg[idx(u)]++;
  }
 }
};
unsigned long long pnodes,tnodes;
int pack(M m){
 if(!m)return 0;
 auto &z=findEntry(pCache,m);if(z.key==m)return z.val;
 Family f(m);
 if(!f.len)return 0;
 if(m!=f.uni)return pack(f.uni);
 pnodes++;
 // A triangle on two private edges may replace its only possible obstructing pack member.
 int best=0,i=-1;
 for(int j=0;j<f.len;j++){
  M t=f.tr[j];int cnt=0;
  for(M u=t;u;u&=u-1){int h=idx(u);cnt+=f.deg[h]==1;if(i<0||f.deg[h]>f.deg[i])i=h;}
  if(cnt>=2){best=1+pack(m^t);z={m,best};return best;}
 }
 int odd=0;
 for(int i=0;i<10;i++){
  int deg=0;for(int j=0;j<10;j++)if(j!=i&&(m&edge(i,j)))deg++;
  odd+=deg%2;
 }
 int top=(pop(m)-odd/2)/3;
 for(int j=0;j<ne[i];j++){
  M t=edges[i][j];if(t&~m)continue;
  best=max(best,1+pack(m^t));
  if(best>=top)break;
 }
 if(best<top)best=max(best,pack(m^bit(i)));
 z={m,best};return best;
}
int cover(M m){
 if(!m)return 0;
 auto &z=findEntry(tCache,m);if(z.key==m)return z.val;
 Family f(m);
 if(!f.len)return 0;
 if(m!=f.uni)return cover(f.uni);
 tnodes++;
 int maxcost=-1;M candidates=0;
 // Branch on a triangle, pruning a private edge in favour of any other edge on it.
 for(int j=0;j<f.len;j++){
  M t=f.tr[j],usable=0;int x=0;
  for(M u=t;u;u&=u-1){int i=idx(u);x+=f.deg[i];if(f.deg[i]>1)usable|=bit(i);}
  if(!usable)usable=t&-t;
  if(pop(usable)==1){int a=1+cover(m^usable);z={m,a};return a;}
  x+=100*(pop(usable)==2);
  if(x>maxcost)maxcost=x,candidates=usable;
 }
 int best=E;
 for(M h=candidates;h;h&=h-1)best=min(best,1+cover(m^(h&-h)));
 z={m,best};return best;
}

// Components under sharing edges, projected back to their graph edges.
int classify(M m){
 Family f(m);M left=f.uni;int bad=0,good=0;
 while(left){
  M c=left&-left,before;
  do{before=c;for(int i=0;i<f.len;i++)if(f.tr[i]&c)c|=f.tr[i];}while(before!=c);
  left&=~c;int order=0;
  for(int v=0;v<10;v++)for(int w=0;w<10;w++)if(v!=w && (edge(v,w)&c)){order++;break;}
  if((order==4||order==5)&&pop(c)==order*(order-1)/2)good++;else bad++;
 }
 return !bad?0:!good?1:2;
}
#ifndef USE_EXACT_AS_LIBRARY
int main(int argc,char**argv){
 int limit=argc>=2?stoi(argv[1]):9;
 assert(1<=limit&&limit<=10);
 string prefix=argc>=3?argv[2]:"graph";
 ofstream hist("exact_histogram.tsv");
 hist<<"order\tnu\ttau\tcount\n";
 for(int n=1;n<=limit;n++){
  init(n);int len=0,viol=0,tight=0,bad=0,bnum=0,bden=1;
  M m,witness=0;
  map<pair<int,int>,int> data;
  ifstream in(prefix+"."+to_string(n));if(!in.good())return 2;
  while(in>>m){
   len++;
   int p=pack(m),t=cover(m);
   assert(t>=p&&t<=3*p);
   data[{p,t}]++;
   if(t>2*p){viol++;if(viol<=5)cout<<"violation "<<n<<" "<<m<<" p="<<p<<" t="<<t<<endl;}
   if(t==2*p && p){tight++;if(classify(m)!=0){bad++;if(bad<=10)cout<<"nonclique_tight "<<n<<" "<<m<<" p="<<p<<" t="<<t<<endl;}}
   if(p>0 && t*bden>bnum*p && classify(m)==1)witness=m,bnum=t,bden=p;
   if(len%500000==0)cerr<<"progress n="<<n<<" processed="<<len<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  for(auto &k:data)hist<<n<<"\t"<<k.first.first<<"\t"<<k.first.second<<"\t"<<k.second<<"\n";
  hist.flush();
  cout<<"n="<<n<<" total="<<len<<" violations="<<viol<<" positive_tight="<<tight<<" nonstandard="<<bad<<" max_no_K4_K5_component="<<bnum<<"/"<<bden<<" mask="<<witness<<" pnodes="<<pnodes<<" tnodes="<<tnodes<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
}

#endif
