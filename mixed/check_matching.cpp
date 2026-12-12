// 2026-12-12. Exhaustive labeled graph audit of the one-center lemmas.
// c++ -std=c++17 -O3 check_matching.cpp -o check_matching && ./check_matching 7
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Mask = uint32_t;
static inline unsigned pc(Mask m){return __builtin_popcount(m);}
static inline Mask low(Mask m){return m&-m;}
static inline int idx(Mask m){return __builtin_ctz(m);}
struct Matching {Mask edges; unsigned n;};
struct Count {
 uint64_t graphs=0, colors=0, compulsory=0, both=0, prepaid=0;
};
int main(int argc, char** argv){
 int limit=argc>1?stoi(argv[1]):7;
 assert(2<=limit && limit<=7);
 for(int n=2;n<=limit;n++){
  Mask full=(1u<<n)-1;
  vector<Mask> vertices;
  Mask graph[128]={};
  for(int x=0;x<n;x++)for(int y=0;y<x;y++){
   Mask e=(1u<<x)|(1u<<y);
   for(Mask s=1;s<=full;s++)if(!(e&~s))graph[s]|=1u<<vertices.size();
   vertices.push_back(e);
  }
  Count cnt;
  const Mask all=graph[full];
  vector<Mask> triangles;
  for(Mask s=1;s<=full;s++)if(pc(s)==3)triangles.push_back(graph[s]);
  vector<Matching> matchings;
  auto rec=[&](auto&& self,Mask remaining, Mask occupied, Mask selected)->void{
   matchings.push_back({selected,pc(selected)});
   while(remaining){
    Mask bit=low(remaining);remaining^=bit;
    Mask paired=vertices[idx(bit)];
    if(!(paired&occupied))self(self,remaining,occupied|paired,selected|bit);
   }
  };
  rec(rec,all,0,0);
  for(Mask g=1;g<=all;g++){
   bool ok=true;
   for(auto t:triangles)if(!(t&~g)){ok=false;break;}
   if(!ok)continue;
   cnt.graphs++;
   vector<Matching> M;
   for(auto p:matchings)if(!(p.edges&~g))M.push_back(p);
   // vc[i][v] is the number for g minus edge i, restricted to vertex set v.
   int vc[22][128]={};
   auto fill=[&](int i,Mask h){
    for(Mask v=1;v<=full;v++){
     Mask e=graph[v]&h;
     if(!e)continue;
     Mask xy=vertices[idx(e)];
     int a=vc[i][v^low(xy)],b=vc[i][v^(xy^low(xy))];
     vc[i][v]=1+min(a,b);
    }
   };
   fill(21,g);
   for(Mask e=g;e;e&=e-1)fill(idx(e),g^low(e));
   for(Mask red=0;red<=full;red++){
    cnt.colors++;
    Mask preferred=g&~graph[red], fixed=0;
    unsigned a=0,m=0;
    for(auto p:M){
     unsigned private_count=pc(p.edges&preferred);
     if(private_count<a)continue;
     if(private_count==a){fixed&=p.edges;m=max(m,p.n);}
     else {a=private_count;m=p.n;fixed=p.edges;}
    }
    assert(m>0 && vc[21][full]<=int(2*m-1));
    for(Mask f=fixed;f;f&=f-1){
     int i=idx(f); assert((low(f)&preferred)!=0);
     cnt.compulsory++;
     if(!(vertices[i]&red)){assert(vc[i][full]<=int(2*m-2));cnt.both++;}
     for(Mask w=red;;w=(w-1)&red){
      if(pc(red^w)<=2*m-1){
       assert(vc[i][full^w]<=int(2*m-2));
       cnt.prepaid++;
      }
      if(!w)break;
     }
    }
   }
  }
  cout<<"order "<<n<<" nonempty graphs "<<cnt.graphs<<" colorings "<<cnt.colors
      <<" compulsory "<<cnt.compulsory<<" both blue "<<cnt.both
      <<" eligible prepaid tests "<<cnt.prepaid<<endl;
 }
}
