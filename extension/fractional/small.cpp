// Exhaustive labeled order 5 and 7 checks, plus prescribed order 11.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
using namespace std;
using Graph=array<int,12>;
int n,full;
int count(int a){return __builtin_popcount(a);}
int first(int a){assert(a);return __builtin_ctz(a);}
int bit(int a){return 1<<a;}
void toggle(Graph&g,int i,int j){g[i]^=bit(j);g[j]^=bit(i);}
bool match(const Graph&g,int s){
    if(!s)return true;
    int u=first(s),r=s^bit(u);
    for(int t=g[u]&r;t;t&=t-1)if(match(g,r^(t&-t)))return true;
    return false;
}
bool fc(const Graph&g){
    for(int i=0;i<n;i++)if(!match(g,full^bit(i)))return false;
    return true;
}
// The forced edges of a candidate independent set form an induced matching
// in that set. Complete them to a matching missing just the specified vertex.
bool witness(const Graph&g,int target,int exposed){
    for(int w=1;w<=full;w++)if(count(w)==target){
        int ends=0;
        for(int z=w;z;z&=z-1){
            int e=g[first(z)]&w;
            if(count(e)>1){ends=-1;break;}
            ends|=e;
        }
        if(ends<0)continue;
        for(int z=exposed<0?full:bit(exposed);z;z&=z-1){
            int e=z&-z;
            if(!(e&ends)&&match(g,full^ends^e))return true;
        }
    }
    return false;
}
bool triangle(const Graph&g,int target,int exposed){
    for(int u=0;u<n;u++)for(int v=0;v<u;v++)if(g[u]&bit(v))
        for(int s=g[u]&g[v]&(bit(v)-1);s;s&=s-1){
            int w=first(s);
            Graph h=g;toggle(h,u,v);toggle(h,u,w);toggle(h,v,w);
            if(witness(h,target,exposed))return true;
        }
    return false;
}
void small(int order){
    n=order; full=bit(n)-1;
    int graphs=0,dense=0,rooted=0,bad=0;
    for(int m=0;m<bit(n*(n-1)/2);m++){
        int p=0;Graph g{};
        for(int i=1;i<n;i++)for(int j=0;j<i;j++)if(m&bit(p++))toggle(g,i,j);
        int lo=5,hi=0;
        for(int i=0;i<n;i++){lo=min(lo,count(g[i]));hi=max(hi,count(g[i]));}
        if(lo<2||hi>4||!fc(g))continue;
        ++graphs;
        if(n==7){
            assert(witness(g,4,-1)||triangle(g,4,-1));
            continue;
        }
        if(!witness(g,3,-1)){
            assert(lo>=3);
            ++dense;
        }
        for(int i=0;i<n;i++)if(count(g[i])<=3){
            ++rooted;
            if(!witness(g,3,i)&&!triangle(g,3,i)){
                ++bad;
                // x has degree two with nonadjacent neighbors. All other
                // vertices have degree three, giving the stated diamond.
                assert(count(g[i])==2&&!(g[first(g[i])]&g[i]));
                for(int j=0;j<n;j++)if(j!=i)assert(count(g[j])==3);
            }
        }
    }
    cout<<"order="<<n<<" labeled factor-critical="<<graphs<<" dense="<<dense
        <<" prescribed="<<rooted<<" exceptional="<<bad<<endl;
}
int completions=0;
void restore(Graph&h,int left,int x){
    if(!left){
        ++completions;
        assert(witness(h,5,x)||triangle(h,5,x)||!fc(h));
        return;
    }
    int v=first(left),r=left^bit(v);
    for(int z=r&~h[v];z;z&=z-1){
        int w=first(z);toggle(h,v,w);
        restore(h,r^bit(w),x);
        toggle(h,v,w);
    }
}
int main(){
    small(5);small(7);
    ifstream f("sub11.txt");assert(f.good());
    while(f>>n){
        assert(n==11);full=bit(11)-1;Graph g{};
        for(int i=0;i<n;i++){f>>g[i];assert(!f.fail());}
        for(int x=0;x<n;x++)restore(g,full^bit(x),x);
    }
    assert(completions>0);
    cout<<"order=11 prescribed completions="<<completions<<endl;
}
