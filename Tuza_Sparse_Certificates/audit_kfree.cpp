// Independent arithmetic and enumeration checks for the K4-free theorem.
// c++ -std=c++17 -O3 audit_kfree.cpp -o audit_kfree
// ./audit_kfree [optional output of reduce_jointgen 11]
// No libraries other than ISO C++ headers. Clang/GCC bit primitives.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using Row=int;
using Rows=array<Row,12>;
int b(int i) { return 1<<i; }
int pop(int x) {return __builtin_popcount(unsigned(x));}
int low(int x) {assert(x);return __builtin_ctz(unsigned(x));}
int full(int n) {return b(n)-1;}
U paircode(int i,int j) {
    if(i>j)swap(i,j);
    assert(0<=i && i<j && j<11);
    return U(1)<<(j*(j-1)/2+i);
}
void add(Rows &A,int i,int j){
    assert(i!=j); A[i]|=b(j); A[j]|=b(i);
}
Rows decode(U text,int n){
    Rows A{};
    for(int j=1;j<n;j++)for(int i=0;i<j;i++)
        if(text&paircode(i,j))add(A,i,j);
    return A;
}

// Ordered-cell refinement. At each branch individualize a vertex in the
// largest cell still having vertices distinguishable in the adjacency
// matrix. When only true twins remain, any within-cell ordering works.
using Cells=vector<int>;
U canonical(const Rows&A,Cells groups){
    int split=-1,largest=1;
    while(true){
        Cells next;
        bool changed=false;
        for(int group:groups){
            if(pop(group)==1){next.push_back(group);continue;}
            map<U,int,greater<U>> at;
            for(int h=group;h;h&=h-1){
                int x=low(h);
                U sig=0;
                for(int j:groups)sig=sig*16+pop(A[x]&j);
                at[sig]|=b(x);
            }
            if(at.size()>1)changed=true;
            for(auto &kv:at)next.push_back(kv.second);
        }
        if(!changed)break;
        groups.swap(next);
    }
    for(int j=0;j<int(groups.size());j++){
        int G=groups[j],x=low(G);
        if(pop(G)<=largest)continue;
        for(int t=G;t;t&=t-1){
            int y=low(t);
            if((A[x]^A[y])&~(b(x)|b(y))){
                split=j; largest=pop(G);break;
            }
        }
    }
    if(split<0){
        int order[12],n=0;
        U v=0;
        for(int G:groups)for(int h=G;h;h&=h-1)order[n++]=low(h);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)
            if(A[order[i]]&b(order[j]))v|=paircode(i,j);
        return v;
    }
    U best=0;
    int G=groups[split];
    groups.insert(groups.begin()+split,0);
    for(int t=G;t;t&=t-1){
        int x=low(t);
        groups[split]=b(x);groups[split+1]=G^b(x);
        best=max(best,canonical(A,groups));
    }
    return best;
}

// Vertex-cover test by branching on one uncovered edge. The graph is
// unrestricted while branching. All branches have an integral budget.
bool covered(const Rows&A,int vertices,int limit){
    if(limit<0)return false;
    int x=-1,d=0;
    for(int h=vertices;h;h&=h-1){
        int i=low(h),k=pop(A[i]&vertices);
        if(k>d){d=k;x=i;}
    }
    if(x<0)return true;
    if(limit==0)return false;
    int y=low(A[x]&vertices);
    return covered(A,vertices^b(x),limit-1) ||
           covered(A,vertices^b(y),limit-1);
}

// Enumerate matchings, trying the matched branches first. The current
// residual A is the original link with the chosen pairs removed.
bool weak_Konig(Rows&A,int vertices,int pool,int m=0){
    if(!pool)return covered(A,vertices,m);
    int i=low(pool);pool^=b(i);
    for(int r=A[i]&pool;r;r&=r-1){
        int j=low(r);
        A[i]^=b(j);A[j]^=b(i);
        bool ok=weak_Konig(A,vertices,pool^b(j),m+1);
        A[i]|=b(j);A[j]|=b(i);
        if(ok)return true;
    }
    return weak_Konig(A,vertices,pool,m);
}

using Census=array<set<U>,12>;
Census enumerate(){
    // Add a maximum-degree vertex to every representative. This reverses
    // the minimum-degree augmentation used in the manuscript generator.
    set<U> last{0};
    Census selected;
    array<int,12> total={1,1,2,3,7,14,38,107,410,1897,12172,105071};
    array<int,12> min2={0,0,0,0,1,2,6,17,83,438,3494,36569};
    array<int,12> hard={0,0,0,0,0,0,0,0,0,4,2,210};
    for(int n=1;n<=11;n++){
        set<U> now;
        for(U text:last){
            auto A=decode(text,n);
            int D=0;
            for(int i=0;i<n-1;i++)D=max(D,pop(A[i]));
            for(int S=0;S<b(n-1);S++){
                int d=pop(S);
                if(d<D)continue;
                bool valid=true;
                for(int t=S;t;t&=t-1){
                    int w=low(t);
                    if(A[w]&S || pop(A[w])>=d){valid=false;break;}
                }
                if(!valid)continue;
                auto B=A;
                for(int t=S;t;t&=t-1)add(B,low(t),n-1);
                now.insert(canonical(B,{full(n)}));
            }
        }
        int good=0;
        for(U text:now){
            auto A=decode(text,n);
            bool yes=true;
            for(int i=0;i<n;i++){
                if(pop(A[i])<2)yes=false;
                for(int t=A[i];t;t&=t-1)assert(!(A[i]&A[low(t)]));
            }
            if(!yes)continue;
            good++;
            if(!weak_Konig(A,full(n),full(n)))selected[n].insert(text);
        }
        cout<<"order "<<n<<": "<<now.size()<<" triangle-free, "<<good
            <<" minimum-degree, "<<selected[n].size()<<" survive"<<endl;
        assert(int(now.size())==total[n] && good==min2[n] && int(selected[n].size())==hard[n]);
        last.swap(now);
    }
    return selected;
}

// For each deleted root, enumerate every matching directly. The missed
// common positions D force their residual neighbors and Z-D into C.
// The size of a minimum additional cover is decided by vertex branching.
struct Choices{
    int d=0;
    int status[5][16]{};   // row d is ordinary; 1 allowed, 2 has a safe realization
};

void visit_options(Rows&A,int W,int Z,int matched,int supply,Choices &out){
    if(supply){
        int x=low(supply);supply^=b(x);
        visit_options(A,W,Z,matched,supply,out);
        for(int H=A[x]&supply;H;H&=H-1){
            int y=low(H);
            A[x]^=b(y);A[y]^=b(x);
            visit_options(A,W,Z,matched|b(x)|b(y),supply^b(y),out);
            A[x]|=b(y);A[y]|=b(x);
        }
        return;
    }
    int m=pop(matched)/2, safety=1;
    int X=W^Z;
    for(int h=X;h;h&=h-1)if(A[low(h)]&X)safety=2;
    for(int D=Z;;D=(D-1)&Z){
        int forced=Z^D,mark=0,k=0;
        for(int h=Z;h;h&=h-1,k++){
            int u=low(h);
            if(D&b(u)){
                mark|=b(k);
                forced|=A[u]&W;
            }
        }
        assert(!(forced&D));
        int need=m-pop(forced);
        if(covered(A,W^forced,need+1)){
            int w=0;
            for(int h=Z;h;h&=h-1,w++)
                if(!(matched&b(low(h))))out.status[w][mark]=max(out.status[w][mark],safety);
            if(covered(A,W^forced,need))
                out.status[out.d][mark]=max(out.status[out.d][mark],safety);
        }
        if(!D)break;
    }
}

Choices options(Rows A,int n,int root,bool lowlink){
    Choices out;
    int Z=A[root],W=full(n)^b(root);
    out.d=pop(Z);
    if(out.d>4){assert(!lowlink);return out;}
    visit_options(A,W,Z,0,W,out);
    if(lowlink){
        for(int typ=0;typ<=out.d;typ++)for(int D=0;D<b(out.d);D++){
            if(!out.status[typ][D])continue;
            bool minimal=true;
            for(int I=0;I<D;I++)if(!(I&~D) && out.status[typ][I])minimal=false;
            if(minimal)assert(out.status[typ][D]==2);
        }
    }
    return out;
}

int viable(const Choices&A,const Choices&B){
    if(A.d!=B.d)return 0;
    int d=A.d,answer=0;
    assert(d<=4);
    int permutation[5]={0,1,2,3,4};
    do{
        int mapset[16]={};
        for(int t=1;t<b(d);t++)
            mapset[t]=mapset[t&(t-1)]|b(permutation[low(t)]);
        bool ok=true;
        for(int w=0;w<=d&&ok;w++)for(int X=0;X<b(d)&&ok;X++)
            if(A.status[w][X])for(int Y=0;Y<b(d);Y++){
                int a=A.status[w][X],c=B.status[permutation[w]][Y];
                if(c && !(mapset[X]&Y) && max(a,c)==2){ok=false;break;}
            }
        answer+=ok;
    }while(next_permutation(permutation,permutation+d));
    return answer;
}

void local_tests(const Census&survivors){
    const U low_masks[]={4067537664ULL,4135170816ULL,4202041088ULL,
                         27632108976ULL,761755033760ULL,1034927321856ULL};
    const int charges[6][10]={
       {30,30,30,30,30,30,30,30,0},
       {30,30,30,30,20,20,20,20,0},
       {30,30,30,30,30,30,10,10,0},
       {30,30,30,30,30,30,30,0,0},
       {7,7,7,7,7,7,7,7,7,7},
       {7,7,7,7,7,7,7,7,7,7}};
    struct Position{int k,x;Choices state;};
    vector<Position> low_data;
    set<U> used;
    for(int k=0;k<6;k++){
        int n=k<4?9:10;
        Rows A=decode(low_masks[k],n);
        U key=canonical(A,{full(n)});
        assert(used.insert(key).second && survivors[n].count(key));
        int incoming=0;
        for(int x=0;x<n;x++){
            low_data.push_back({k,x,options(A,n,x,true)});
            incoming+=charges[k][x];
            if(k==1&&x<4)assert(pop(A[x])==3);
        }
        assert(incoming>=1370-130*n);
        if(k==1)assert(A[8]==15 && charges[k][8]==0);
    }
    int exceptions=0;
    for(auto &P:low_data)for(auto &R:low_data){
        int count=viable(P.state,R.state);
        if(count){
            exceptions++;
            assert(P.k==1&&R.k==1&&P.x==8&&R.x==8&&count==16);
        }
    }
    assert(exceptions==1);
    cout<<"Low-low compatible roots B8,B8 with 16 bijections."<<endl;
    map<int,int> counts;
    for(U text:survivors[11]){
        Rows A=decode(text,11);
        int adjacent_candidates=0;
        int power[11]={};
        for(int x=0;x<11;x++){
            Choices Ux=options(A,11,x,false);
            for(auto &P:low_data)if(viable(Ux,P.state)){
                if(P.k==1 && P.x<4)adjacent_candidates|=b(x);
                power[x]=max(power[x],charges[P.k][P.x]);
            }
        }
        for(int S=adjacent_candidates;S;S&=S-1)assert(!(A[low(S)]&adjacent_candidates));
        int largest=0;
        for(int S=0;S<b(11);S++)if(pop(S)<=5){
            int amount=0;
            for(int h=S;h;h&=h-1){
                int v=low(h);
                if(A[v]&S){amount=-1;break;}
                amount+=power[v];
            }
            largest=max(largest,amount);
        }
        assert(largest<=60);counts[largest]++;
    }
    map<int,int> expected{{0,100},{20,16},{30,55},{40,7},{50,8},{60,24}};
    assert(counts==expected);
    cout<<"Order 11 charges";
    for(auto &v:counts)cout<<" ("<<v.first<<","<<v.second<<")";
    cout<<endl;
}

void order_twelve(){
    vector<pair<int,int>> options;
    for(int A=0;A<32;A++)if(pop(A)==2)for(int B=A+1;B<32;B++)
        if(pop(B)==2 && !(A&B))options.emplace_back(A,B);
    assert(options.size()==15);
    int patterns=0;
    for(auto second:options)for(auto third:options)if(second<=third)
        for(int S=0;S<32;S++)if(pop(S)>=2 && pop(S)<=4){
            Rows A{};
            int i=5;
            for(auto p:{options[0],second,third}){
                add(A,i,i+1);
                for(int t=p.first;t;t&=t-1)add(A,i,low(t));
                for(int t=p.second;t;t&=t-1)add(A,i+1,low(t));
                i+=2;
            }
            for(int t=S;t;t&=t-1)add(A,11,low(t));
            if(any_of(A.begin(),A.end(),[](int q){return pop(q)<2;}))continue;
            assert(weak_Konig(A,full(12),full(12)));
            patterns++;
        }
    assert(patterns==2190);
    cout<<"Order 12 excluded "<<patterns<<" patterns."<<endl;
}

int main(int argc,char**argv){
#ifdef NDEBUG
#error This checker requires active assertions.
#endif
    auto survivors=enumerate();
    if(argc>1){
        ifstream input(argv[1]);assert(input);
        Census supplied;
        int n;U m;string deg;
        while(input>>n>>m>>deg){
            assert(n>=9&&n<=11);
            Rows A=decode(m,n);
            assert(supplied[n].insert(canonical(A,{full(n)})).second);
        }
        assert(supplied==survivors);
        cout<<"The independently generated survivors equal the supplied set up to relabeling."<<endl;
    }
    local_tests(survivors);
    order_twelve();
    cout<<"PASS K4-free independent check."<<endl;
}
