// Triangle-free subcubic representatives by minimum-degree extension.
// Adapted from the supplied small/graphs.cpp. A 192-bit key stores a graph
// of up to 20 vertices. No equality between non-isomorphic masks is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Mask=uint64_t;
static constexpr int N=20;
inline int countbits(unsigned x){return __builtin_popcount(x);}
inline int first(unsigned x){return __builtin_ctz(x);}
using Key=array<uint64_t,3>;
inline int index_of(int i,int j){return i*(i-1)/2+j;}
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
     for(int t=0;t<k;t++)a=(a<<2)+countbits(adj[v]&c[t]);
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
 Key rec(Part c,int k)const{
  refine(c,k);
  if(k==n){
   Key r{};
   for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(adj[first(c[i])]&c[j]){
    int t=index_of(i,j);r[t/64]|=uint64_t(1)<<(t%64);
   }
   return r;
  }
  int h=-1,best=N+1;
  for(int j=0;j<k;j++){int sz=countbits(c[j]);if(sz>=2 && sz<best)best=sz,h=j;}
  Part d=c;for(int j=k-1;j>h;j--)d[j+1]=c[j];
  Key res;res.fill(~uint64_t(0)); unsigned tried=0;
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
 Key operator()()const{Part c={};c[0]=(1u<<n)-1;return rec(c,1);}
 void init(int size,const Key&m){
  n=size;fill(adj,adj+N,0);
  for(int i=1;i<n;i++)for(int j=0;j<i;j++){
   int t=index_of(i,j);
   if((m[t/64]>>(t%64))&1){adj[i]|=1u<<j;adj[j]|=1u<<i;}
  }
 }

};
using U=unsigned;
inline U bit(int v){return 1u<<v;}
bool stable(const Canon&g,U a,int target){
 if(target<=0)return true;
 while(countbits(a)>=target){
  int i=first(a);a^=bit(i);
  if(stable(g,a&~g.adj[i],target-1))return true;
 }
 return false;
}
void output(const Canon&g,ostream&o){
 o<<g.n;for(int i=0;i<g.n;i++)o<<" "<<g.adj[i];o<<'\n';
}
int main(int argc,char**argv){
 assert(argc==5);
 int nmax=atoi(argv[1]); int edgeTarget=atoi(argv[2]), alpha=atoi(argv[3]);
 assert(nmax<=N);
 ofstream o(argv[4]);assert(o.good());
 vector<Key> prior(1);
 for(int n=1;n<=nmax;n++){
   vector<Key> current;
   for(const Key&m:prior){
     Canon g{};g.init(n,m);
     int dmin=n,ed=0;
     unsigned full=bit(n-1)-1, banned=0;
     for(int i=0;i<n-1;i++){
         int d=countbits(g.adj[i]);ed+=d; dmin=min(dmin,d);
         if(d==3)banned|=bit(i);
     }
     ed/=2;
     auto push=[&](U s){
       int d=countbits(s);
       int l=nmax-n;
       if(ed+d+3*l<edgeTarget)return;
       if(edgeTarget>=0&&ed+d>edgeTarget)return;
       for(int i=0;i<n-1;i++)if(countbits(g.adj[i])+int(bool(s&bit(i)))<d)return;
       if(n>=alpha+1&&stable(g,full^s,alpha))return;
       Canon a=g; a.adj[n-1]=s;
       for(U u=s;u;u&=u-1)a.adj[first(u)]|=bit(n-1);
       current.push_back(a());
     };
     U valid=full^banned;
     push(0);
     for(U ii=valid;ii;ii&=ii-1){
       int i=first(ii);push(bit(i));
       if(!dmin)continue;
       for(U jj=(ii^(ii&-ii))&~g.adj[i];jj;jj&=jj-1){
         int j=first(jj);push(bit(i)|bit(j));
         if(dmin<2)continue;
         for(U kk=(jj^(jj&-jj))&~g.adj[j];kk;kk&=kk-1)push(bit(i)|bit(j)|(kk&-kk));
       }
     }
   }
   sort(current.begin(),current.end());
   current.erase(unique(current.begin(),current.end()),current.end());
   prior.swap(current);
   if(n==nmax)cout<<"base="<<argv[4]<<" order="<<n<<" edges="<<edgeTarget<<" independence_bound="<<alpha<<" graphs="<<prior.size()<<endl;
   if(n==nmax)for(const Key&m:prior){ Canon g{};g.init(n,m);output(g,o); }
 }
 o.close();assert(o.good());
}
