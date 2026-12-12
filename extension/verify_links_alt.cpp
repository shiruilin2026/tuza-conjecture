// Independent reduction for the finite link cases.  C++17, no external input.
// Vertices 0..6 form the complement of a maximum independent set.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdint>
#include <set>
using namespace std;
using Graph = array<int,17>;
int pc(int x){return __builtin_popcount(x);}
int first(int x){assert(x);return __builtin_ctz(x);}
int bit(int x){return 1<<x;}
void flip(Graph& g,int x,int y){g[x]^=bit(y);g[y]^=bit(x);}
bool perfect(const Graph &g, int s){
    if(!s)return true;
    int u=first(s),r=s^bit(u);
    for(int z=g[u]&r;z;z&=z-1)
        if(perfect(g,r^(z&-z)))return true;
    return false;
}
bool near(const Graph &g,int s){
    for(int z=s;z;z&=z-1)if(perfect(g,s^(z&-z)))return true;
    return false;
}
// An independent set in Q-M induces a matching in Q, extendible to M.
bool witness(const Graph &g,int n,int target){
    int full=bit(n)-1;
    for(int s=1;s<=full;s++)if(pc(s)==target){
        int ends=0;
        bool ok=true;
        for(int z=s;z;z&=z-1){
            int v=first(z),e=g[v]&s;
            if(pc(e)>1){ok=false; break;}
            ends|=e;
        }
        if(ok&&near(g,full^ends))return true;
    }
    return false;
}
long long fc=0,need=0;
void order5(){
    for(int mask=0;mask<1024;mask++){
        Graph g{};int z=0;
        for(int i=1;i<5;i++)for(int j=0;j<i;j++,z++)if(mask&bit(z))flip(g,i,j);
        bool pass=true;
        for(int v=0;v<5;v++)if(!perfect(g,31^bit(v)))pass=false;
        if(!pass)continue;
        ++fc;
        if(witness(g,5,3))continue;
        ++need;
        bool good=false;
        for(int t=1;t<32;t++)if(pc(t)==3){
            bool triangle=true;
            for(int y=t;y;y&=y-1)if(pc(g[first(y)]&t)!=2)triangle=false;
            if(!triangle)continue;
            Graph h=g;
            for(int y=t;y;y&=y-1)h[first(y)]&=~t;
            if(witness(h,5,3))good=true;
        }
        assert(good);
    }
    cout<<"a=5 labeled factor-critical="<<fc<<" using one deleted triangle="<<need<<endl;
}
long long countQ=0,skipped=0,cores=0,trials=0;
void add_matching(Graph& h,int n,int s){
    if(!s){
        ++countQ;
        if(witness(h,n,(n+4)/3))return;
        int all=bit(n)-1;
        for(int i=0;i<n;i++)if(!perfect(h,all^bit(i))){++skipped;return;}
        assert(false);
    }
    int v=first(s),r=s^bit(v);
    for(int z=r&~h[v];z;z&=z-1){
        int w=first(z);
        flip(h,v,w);add_matching(h,n,r^bit(w));flip(h,v,w);
    }
}
void order9(){
    Graph h{};
    for(int i:{0,1})for(int j:{2,3})flip(h,i,j);
    for(int t:{0,2}){
        flip(h,t,t+4);flip(h,t+4,t+5);flip(h,t+5,t+1);
    }
    for(int i:{4,5,6,7})flip(h,8,i);
    add_matching(h,9,255);
    cout<<"a=9 exceptional residual completions="<<countQ<<" discarded="<<skipped<<endl;
}
bool independent(const Graph& h,int s){
    for(int t=s;t;t&=t-1)if(h[first(t)]&s)return false;
    return true;
}
void extend17(const Graph& h,int rem,int step,array<int,4>& sets){
    if(step==4){
        ++trials;
        // Try the nonroot independent neighbors of x, then subsets of U.
        for(int y=1;y<16;y++)if(pc(y)>=2){
            int allowed=4095;
            for(int t=y;t;t&=t-1)allowed&=~sets[first(t)];
            for(int s=allowed;s;s=(s-1)&allowed)if(pc(s)==7-pc(y)&&independent(h,s))return;
        }
        assert(false);
    }
    int i=0;
    while(i<12&&!((rem>>(i*2))&3))++i;
    assert(i<12);
    for(int j=i+1;j<12;j++)if(((rem>>(2*j))&3)&&!(h[i]&bit(j))){
        sets[step]=bit(i)|bit(j);
        extend17(h,rem-bit(2*i)-bit(2*j),step+1,sets);
    }
}
enum Case { D1, ROOT, U17 };
Case task;
int a;
void test(Graph h){
    ++cores;
    if(task==U17){
        int rem=0;
        for(int i=0;i<12;i++)rem+=(3-pc(h[i]))*bit(2*i);
        array<int,4> sets{};
        extend17(h,rem,0,sets);
    }else{
        for(int x=0;x<(task==ROOT?1:11);x++)add_matching(h,11,2047^bit(x));
    }
}
Graph part{};
int W[7]{};
// If A is a maximum independent set then every independent X in its
// complement has at least |X| neighbors in A, and conversely.
void cross_edges(int j,int used,int edges,int D){
    if(task==U17 && (edges>14||edges+6*(7-j)<14))return;
    if(j==7){
        if(task==U17&&edges!=14)return;
        Graph h=part;
        for(int k=0;k<7;k++)for(int z=W[k];z;z&=z-1)flip(h,k,7+first(z));
        for(int k=7;k<7+a;k++){
            int d=pc(h[k]);if(d>3)return;
            D+=3-d;
        }
        if((task==D1&&D!=1)||(task==ROOT&&D!=0))return;
        test(h);
        return;
    }
    int forbidden=0;
    for(int z=part[j]&(bit(j)-1);z;z&=z-1)forbidden|=W[first(z)];
    for(int s=1;s<bit(a);s++){
        if(s&forbidden)continue;
        int d=pc(part[j])+pc(s),fresh=s>>used;
        if(fresh&(fresh+1))continue; // name new vertices of A in order of first appearance
        int want=(task==ROOT&&j==0)?4:3;
        if(d>want || (task==ROOT && d!=want) || (task==D1&&D+3-d>1))continue;
        int next=used+pc(fresh);
        W[j]=s;
        bool ok=true;
        for(int t=bit(j);t<bit(j+1);t++)if(independent(part,t)){
            int nbr=0;for(int z=t;z;z&=z-1)nbr|=W[first(z)];
            if(pc(nbr)<pc(t)){ok=false;break;}
        }
        if(ok)cross_edges(j+1,next,edges+pc(s),D+want-d);
    }
}
// The graph outside A is a union of paths and cycles.  Codes 1..7
// specify paths by order and 8..11 specify cycles of order 4..7.
void components(int n,int low){
    if(n==7){
        if(task==ROOT && part[0])return;
        int d=0;for(int i=0;i<7;i++)d+=pc(part[i]);
        cross_edges(0,0,d/2,0);return;
    }
    for(int code=low;code<=11;code++){
        int len=code<=7?code:code-4;
        if(n+len>7)continue;
        for(int j=n+1;j<n+len;j++)flip(part,j-1,j);
        if(code>7)flip(part,n,n+len-1);
        components(n+len,code);
        if(code>7)flip(part,n,n+len-1);
        for(int j=n+1;j<n+len;j++)flip(part,j-1,j);
    }
}
int main(){
    order5();order9();
    for(Case t:{D1,ROOT,U17}){
        task=t;a=task==U17?5:4;
        cores=countQ=trials=skipped=0;
        components(0,1);
        cout<<"case "<<(t==D1?"a=11 D=1":t==ROOT?"a=11 regular":"a=17 core")
            <<" presentations="<<cores<<" Q completions="<<countQ
            <<" discarded="<<skipped<<" extensions="<<trials<<endl;
    }
}
