// All partitions of K9 into 18 two-edge paths have a packing of four
// triangles whose twelve edges belong to different paths.
// A decision tree explores pairings only at possible blockers.
// Compile with c++ -O3 -std=c++17 nine.cpp -o nine
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <ctime>
using namespace std;
using M=uint64_t;
inline M bit(int j){return 1ULL<<j;}
inline int lo(M g){return __builtin_ctzll(g);}
inline int pop(M g){return __builtin_popcountll(g);}
int e(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
M tri(int i,int j,int k){return bit(e(i,j))|bit(e(i,k))|bit(e(j,k));}
M adj[36],freePairs[36];
vector<M> choices;
long long calls[19],edges[19],nodes;
int pathA[18],pathB[18];
constexpr int C=7560;
M alive[19][C];
void build(){
 for(int i=1;i<9;i++)for(int j=0;j<i;j++)
   for(int k=0;k<9;k++)if(k!=i&&k!=j)adj[e(i,j)]|=bit(e(i,k))|bit(e(j,k));
 for(int i=0;i<36;i++)freePairs[i]=adj[i]&(~M(0)<<(i+1));
 int a[9]={0,1,2,3,4,5,6,7,8};
 do{
   if(a[0]||a[1]>a[2]||a[3]>a[4]||a[4]>a[5]||a[6]>a[7]||a[7]>a[8]||a[3]>a[6])continue;
   M f=tri(a[0],a[1],a[2])|tri(a[3],a[4],a[5])|tri(a[6],a[7],a[8]);
   for(int i=0;i<3;i++)for(int j=3;j<6;j++)for(int k=6;k<9;k++)choices.push_back(f|tri(a[i],a[j],a[k]));
 }while(next_permutation(a,a+9));
 assert(choices.size()==C);
}
bool rec(int d,M avail,int n){
 ++nodes;calls[d]++;
 if(nodes%1000000==0)cerr<<nodes<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
 if(!n){
  cout<<"No surviving transversal at depth "<<d<<endl;
  for(int h=0;h<d;++h)cout<<pathA[h]<<" "<<pathB[h]<<endl;
  return false;
 }
 int best=200;M at=0;
 for(int i=0;i<n;i++){
    M x=alive[d][i]&avail;
    if(i&&best<3&&pop(x)>8)continue;
    int cost=0;
    for(M u=x;u&&cost<best;u&=u-1)cost+=pop(freePairs[lo(u)]&x);
    if(!cost)return true;
    if(cost<best)best=cost,at=x;
 }
 edges[d]+=best; M old[36]; for(M p=at;p;p&=p-1)old[lo(p)]=freePairs[lo(p)];
 for(M p=at;p;p&=p-1){
    int i=lo(p);
    for(M q=freePairs[i]&at;q;q&=q-1){
       int j=lo(q);
       M y=bit(i)|bit(j);int m=0;
       for(int k=0;k<n;k++){
          M r=alive[d][k];
          if((r&y)!=y)alive[d+1][m++]=r;
       }
       pathA[d]=i;pathB[d]=j;
       if(!rec(d+1,avail^y,m))return false;
       freePairs[i]^=bit(j);
    }
 }
 for(M p=at;p;p&=p-1){
    int i=lo(p);
    freePairs[i]=old[i];
 }
 return true;
}
int main(){
 build();
 M y=bit(e(0,1))|bit(e(0,2));int n=0;
 pathA[0]=e(0,1);pathB[0]=e(0,2);
 for(M r:choices)if((r&y)!=y)alive[1][n++]=r;
 bool pass=rec(1,(bit(36)-1)^y,n);
 cout<<"initial "<<choices.size()<<" surviving "<<n<<endl;
 for(int i=0;i<=18;i++)if(calls[i])cout<<"depth "<<i<<" nodes "<<calls[i]<<" splits "<<edges[i]<<endl;
 cout<<"nodes "<<nodes<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<" proof "<<pass<<endl;
 return pass?0:1;
}
