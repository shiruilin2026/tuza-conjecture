// Challenge every possible completion of a hard residual H to Q.
// A branch can be cut only by an actual improving switch, or when all
// possible partners of some unmatched vertex have been excluded.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <ctime>
#include <vector>
using namespace std;
using G=array<unsigned,32>;
using U=unsigned;
U b(int v){return 1u<<v;}
int low(U a){return __builtin_ctz(a);}
int pop(U a){return __builtin_popcount(a);}
inline void change(G&h,int a,int c){h[a]^=b(c);h[c]^=b(a);}
// In a maximum independent set a vertex of degree <=1 may be included.
bool stable(const G&h,U s,int r){
    if(r<=0)return true;
    if(pop(s)<r)return false;
    int v=low(s);
    U N=h[v]&s;
    if(stable(h,s^b(v)^N,r-1))return true;
    if(pop(N)<=1)return false;
    return stable(h,s^b(v),r);
}
bool perfect(const G&h,U s){
    if(s==0)return true;
    int v=low(s);
    for(U t=s&h[v];t;t&=t-1)if(perfect(h,s^b(v)^(t&-t)))return true;
    return false;
}
int n,maxalpha,root;
bool requireIndependent;
U all;
int mates[32];U cand[32];
long long total=0,instances=0,assignments=0,finals=0,worst=0,unresolved=0;
bool good17(const G& h){
    if (stable(h,all,7))return true;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(h[i]&b(j))for(U t=h[i]&h[j]&(b(j)-1);t;t&=t-1){
      G q=h;int k=low(t);change(q,i,j);change(q,j,k);change(q,k,i);
      if(stable(q,all,8))return true;
    }
    return false;
}
bool good_switch(const G&h,int x,int u,int v){
    if(n==17){
        G r=h;change(r,x,u);change(r,u,v);
        return good17(r);
    }

    // For the three subcubic families require a direct independence
    // certificate even if a switched residual now has a triangle.
    if((n==13||n==19||n==25)&&!requireIndependent && (h[u]&h[v]&~b(x)))return true;
    U set=all&~(h[x]|h[u]|b(v));
    return stable(h,set,maxalpha-1);
}
// Test all alternating simple paths from the exposed vertex x through
// already selected pairs, then one possible first unknown pair.
bool filter(G&h,int x,U known,U unknown){
    for(U nb=h[x];nb;nb&=nb-1){
        int u=low(nb);
        if(known&b(u)){
            int v=mates[u];
            if(good_switch(h,x,u,v))return false;
            change(h,x,u);change(h,u,v);
            bool pass=filter(h,v,known^b(u)^b(v),unknown);
            change(h,x,u);change(h,u,v);
            if(!pass)return false;
        } else if(unknown&b(u)){
            for(U t=cand[u];t;t&=t-1){
                int v=low(t);
                if(good_switch(h,x,u,v)){
                    cand[u]&=~b(v);
                    cand[v]&=~b(u);
                    if(!cand[u]||!cand[v])return false;
                }
            }
        }
    }
    return true;
}
void complete(G h){
    ++finals;
    for(int i=0;i<n;i++)if(i!=root&&mates[i]>i)change(h,i,mates[i]);
    for(int i=0;i<n;i++)if(!perfect(h,all^b(i)))return;
    ++unresolved;
    cout<<"uncertain "<<n<<" root="<<root;
    for(int i=0;i<n;i++)cout<<" "<<h[i];
    cout<<endl;
    if(unresolved>20)exit(1);
}
void assign(G&h,U unknown){
    ++assignments;
    for(U tmp=unknown;tmp;tmp&=tmp-1){
        int i=low(tmp);
        cand[i]=unknown&~(h[i]|b(i));
        if(!cand[i])return;
    }
    if(!filter(h,root,all^unknown^b(root),unknown))return;
    if(!unknown){complete(h);return;}
    int i=low(unknown);
    for(U t=unknown;t;t&=t-1)if(pop(cand[low(t)])<pop(cand[i]))i=low(t);
    U left=cand[i];
    for(U t=left;t;t&=t-1){
        int j=low(t);
        mates[i]=j;mates[j]=i;
        assign(h,unknown^b(i)^b(j));
    }
}
void examine(G h,bool sub){
    ++total;
    if(n==17?good17(h):stable(h,all,maxalpha+1))return;
    ++instances;
    for(root=sub?0:n-1;root<n;root++){
        int exc=-1;for(int i=0;i<n;i++)if(pop(h[i])==4)exc=i;
        if(exc>=0&&root!=exc)continue;
        if(sub&&pop(h[root])<2)continue;
        long long old=assignments;
        assign(h,all^b(root));
        worst=max(worst,assignments-old);
    }
}
void deficiency(G&h,int i){
    if(i==n-1){examine(h,false);return;}
    int u=0;
    while(u<n-5&&pop(h[u])==3)++u;
    assert(u<n-5);
    for(int v=u+1;v<n-5;v++)if(pop(h[v])<3&&!(h[u]&b(v))){
        change(h,i,u);change(h,i,v);change(h,i,n-1);
        deficiency(h,i+1);
        change(h,i,u);change(h,i,v);change(h,i,n-1);
    }
}
int main(int argc,char**argv){
    assert(argc==2);string name=argv[1];requireIndependent=name[0]=='h';ifstream f(name);
    assert(f.good());
    int m;
    while(f>>m){
        G h{};for(int i=0;i<m;i++){f>>h[i];assert(!f.fail());}
        if(name[0]=='h'||name[0]=='t')n=m;
        if(name[0]=='x')n=m+1;
        if(name[0]=='u')n=m+5;
        all=b(n)-1;maxalpha=(n+2)/3;
        if(name[0]=='h'||name[0]=='t')examine(h,true);
        if(name[0]=='x'){
            bool ok=true;
            for(int i=0;i<m;i++)if(pop(h[i])<3){
                if(pop(h[i])!=2||h[i]&h[m]){ok=false;break;}
                change(h,i,m);
            }
            if(ok)examine(h,false);
        }
        if(name[0]=='u')deficiency(h,m);
    }
    cout<<name<<" completed="<<total<<" bad="<<instances<<" assignments="<<assignments<<" worst="<<worst<<" finals="<<finals<<" open="<<unresolved<<endl;
    assert(total>0&&unresolved==0);
}
