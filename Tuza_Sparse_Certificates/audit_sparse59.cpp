// Independent degree-five / degree-nine orbit count and local verification.
// Run with two arguments, generated reduce_59.inputs and reduce_59_all.certs.
// c++ -std=c++17 -O3 audit_sparse59.cpp -o audit_sparse59
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must stay enabled.
#endif
using A4=array<int,4>;
using A9=array<int,9>;
using Label=pair<int,int>;
using EdgeSet=set<string>;
int bit(int x){return 1<<x;}
int first(int s){return __builtin_ctz(s);}
int pop(int s){return __builtin_popcount(s);}
vector<A4> permutations4;
int pair_number(int i,int j){
    if(i>j)swap(i,j);
    return j*(j-1)/2+i;
}
int permute_graph(int g,const A4&order){
    int val=0;
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)
        if(g&bit(pair_number(order[i],order[j])))val|=bit(pair_number(i,j));
    return val;
}
// The four extra vertices have neighborhoods in A represented by four
// 4-bit rows. Sort those rows and minimize lexicographically over the
// allowable permutations of A. Then minimize the graph on the four
// extra vertices using all orderings attaining those same sorted rows.
struct Orbit{
    A4 best;
    set<A4> attaining;
    Orbit(A4 rows,int missing){
        best.fill(16);
        for(const A4&p:permutations4){
            if(missing && max(p[0],p[1])>1)continue;
            A4 renamed{};
            for(int i=0;i<4;i++)for(int j=0;j<4;j++)
                if(rows[i]&bit(j))renamed[i]|=bit(p[j]);
            for(const A4&q:permutations4){
                A4 seq={{renamed[q[0]],renamed[q[1]],renamed[q[2]],renamed[q[3]]}};
                if(seq<best){best=seq;attaining.clear();}
                if(seq==best)attaining.insert(q);
            }
        }
    }
    int mask(int g) const{
        int out=64;
        for(const A4&o:attaining)out=min(out,permute_graph(g,o));
        return out;
    }
    int key(int g)const{
        int value=0;
        for(auto x:best)value=value*16+x;
        return value*64+mask(g);
    }
};
void add(A9&A,int u,int v){A[u]|=bit(v);A[v]|=bit(u);}
bool cover(const A9&A,int R,int limit){
    if(limit<0)return false;
    for(int t=R;t;t&=t-1){
        int u=first(t),S=A[u]&R;
        if(S){
            int v=first(S);
            return cover(A,R^bit(u),limit-1)||cover(A,R^bit(v),limit-1);
        }
    }
    return true;
}
// Try every matching. At a leaf decide vertex cover by splitting on a
// remaining edge instead of computing a maximum matching outside a cover.
bool reducible(A9&A,int left=511,int size=0){
    if(!left)return cover(A,511,size);
    int u=first(left);left^=bit(u);
    for(int t=A[u]&left;t;t&=t-1){
        int v=first(t);
        A[u]^=bit(v);A[v]^=bit(u);
        bool ok=reducible(A,left^bit(v),size+1);
        add(A,u,v);
        if(ok)return true;
    }
    return reducible(A,left,size);
}
set<Label> census(){
    A4 p={0,1,2,3};
    do{permutations4.push_back(p);}while(next_permutation(p.begin(),p.end()));
    set<Label> out;
    for(int missing:{0,1}){
        int all=0,good=0,remaining=0;
        for(int i=0;i<16;i++)for(int j=i;j<16;j++)
        for(int k=j;k<16;k++)for(int t=k;t<16;t++){
            A4 rows={i,j,k,t};
            Orbit canon(rows,missing);
            if(canon.best!=rows)continue;
            for(int g=0;g<64;g++){
                if(g!=canon.mask(g))continue;
                all++;
                A9 A{};
                for(int a=0;a<4;a++){
                    add(A,a,8);
                    for(int b=0;b<a;b++){
                        if(!missing||a!=1)add(A,a,b);
                        if(g&bit(pair_number(a,b)))add(A,4+a,4+b);
                    }
                    for(int j=0;j<4;j++)if(rows[a]&bit(j))add(A,4+a,j);
                }
                bool valid=true;
                for(int a=0;a<9;a++){
                    if(pop(A[a])<2)valid=false;
                    if(pop(A[a])==2)for(int H=A[a];H;H&=H-1)
                        if(pop(A[first(H)])==2 && (A[first(H)]&A[a]))valid=false;
                }
                if(!valid)continue;
                good++;
                if(reducible(A))continue;
                remaining++;out.insert({missing,canon.key(g)});
            }
        }
        cout<<(missing?"missing":"complete")<<" orbit, degree, WKE: "
            <<all<<" "<<good<<" "<<remaining<<endl;
        assert(all==(missing?56384:12584));
        assert(good==(missing?43161:9357));
        assert(remaining==(missing?24543:5623));
    }
    return out;
}
string edge(char x,char y){
    assert(x!=y);
    return x<y?string{x,y}:string{y,x};
}
EdgeSet decode(string s){
    EdgeSet E;
    assert(s.size()%2==0);
    for(size_t i=0;i<s.size();i+=2)E.insert(edge(s[i],s[i+1]));
    return E;
}
EdgeSet clique(string s){
    EdgeSet E;
    for(size_t i=0;i<s.size();i++)for(size_t j=0;j<i;j++)E.insert(edge(s[i],s[j]));
    return E;
}
string neighbors(const EdgeSet&E,char x){
    string S;
    for(const auto &e:E){
        if(e[0]==x)S+=e[1];
        if(e[1]==x)S+=e[0];
    }
    sort(S.begin(),S.end());return S;
}
bool touches(string e,const string&C){
    return C.find_first_of(e)!=string::npos;
}
Label index_of(const EdgeSet&E){
    assert(neighbors(E,'v')=="abcdw"&&neighbors(E,'w')=="abcdrstuv");
    int missing=!E.count("ab");
    for(string uv:clique("abcd"))if(uv!="ab")assert(E.count(uv));
    for(auto&e:E)assert(e.find_first_not_of("abcdrstuvw")==string::npos);
    A4 rows{};
    int g=0;
    for(int i=0;i<4;i++){
        for(int j=0;j<4;j++)if(E.count(edge('r'+i,'a'+j)))rows[i]|=bit(j);
        for(int j=0;j<i;j++)if(E.count(edge('r'+i,'r'+j)))g|=bit(pair_number(i,j));
    }
    return {missing,Orbit(rows,missing).key(g)};
}
map<string,int> counts;
bool local(ifstream&f,const EdgeSet&E,string centers,int extra,string group){
    string p,c,z;
    assert(f>>p);
    if(p=="expand"||p=="residual"){
        assert((p=="expand"&&centers.size()==3 && group=="third")||
               (p=="residual"&&centers=="vw"&&group=="complete"));
        counts[group+" "+p]++;
        return false;
    }
    assert(f>>c>>z);
    auto C=decode(c);
    for(auto &uv:C)assert(E.count(uv));
    EdgeSet packed;
    assert(p.size()%3==0);
    for(size_t i=0;i<p.size();i+=3){
        auto triangle=clique(p.substr(i,3));
        for(auto&e:triangle){
            assert(E.count(e)&&packed.insert(e).second);
            assert(touches(e,centers)||C.count(e));
        }
    }
    for(char x:centers){
        for(string uv:clique(neighbors(E,x)))if(E.count(uv)){
            assert(C.count(uv)||C.count(edge(x,uv[0]))||C.count(edge(x,uv[1])));
        }
    }
    int gain=2*int(p.size()/3)-int(C.size())-extra;
    if(z=="-"){assert(gain>0);counts[group+" strict"]++;}
    else{
        assert(gain==0&&z.size()==4&&!touches(z,centers+"jk"));
        int residual=0;
        for(auto&e:clique(z))residual+=(E.count(e)&&!packed.count(e));
        assert(residual==5);
        counts[group+" diamond"]++;
    }
    return true;
}
// Exhaust the endpoint-local matching test on a seven-link.
bool endpoint(const A9&A,int W,int m){
    for(int C=0;C<128;C++)if(pop(C)<=m){
        bool ok=true;
        for(int t=W&~C;t;t&=t-1)if(A[first(t)]&~C)ok=false;
        if(ok)return true;
    }
    return false;
}
bool local_matching(A9&A,int left=127,int W=0,int m=0){
    if(!left)return m&&endpoint(A,W,m);
    int x=first(left);left^=bit(x);
    for(int t=left&A[x];t;t&=t-1){
        int y=first(t);
        A[x]^=bit(y);A[y]^=bit(x);
        bool ok=local_matching(A,left^bit(y),W|bit(x)|bit(y),m+1);
        add(A,x,y);if(ok)return true;
    }
    return local_matching(A,left,W,m);
}
void third_stage(ifstream&f,const EdgeSet&E){
    for(char y:string("rstu")){
        string Y=neighbors(E,y);
        int d=Y.size();
        if(d==5){
            bool complete=true;
            for(auto&e:clique(Y))if(!E.count(e))complete=false;
            int common=0;
            for(char z:Y)common+=E.count(edge('v',z));
            assert(!complete||common>=4);
        }
        if(d<5||d>7)continue;
        if(local(f,E,string("vw")+y,7-d,"third"))continue;
        assert(y=='r'&&d==5);
        Y.erase(Y.find('w'),1);
        string V=Y+"wjk";
        vector<string> addl;
        for(char a:Y)for(char b:string("jk"))addl.push_back(edge(a,b));
        addl.push_back("jk");
        for(int X=0;X<512;X++){
            EdgeSet B=E;
            B.insert("jr");B.insert("kr");
            for(int i=0;i<9;i++)if(X&bit(i))B.insert(addl[i]);
            A9 H{};
            for(int i=0;i<7;i++)for(int j=0;j<i;j++)
                if(B.count(edge(V[i],V[j])))add(H,i,j);
            if(pop(H[5])<2||pop(H[6])<2||local_matching(H))continue;
            assert(local(f,B,"vwr",0,"expanded"));
        }
    }
}
int main(int argc,char **argv){
    assert(argc==3);
    auto all=census();
    ifstream input(argv[1]),proof(argv[2]);
    assert(input&&proof);
    int d;string s;
    while(input>>d>>s){
        assert(d==4);
        const EdgeSet E=decode(s);
        auto key=index_of(E);
        assert(all.erase(key)==1);
        if(!local(proof,E,"vw",0,key.first?"incomplete":"complete"))third_stage(proof,E);
    }
    assert(all.empty()&&!(proof>>s));
    for(auto&kv:counts)cout<<kv.first<<" "<<kv.second<<endl;
    cout<<"PASS order-five against order-nine coverage and certificates."<<endl;
}
