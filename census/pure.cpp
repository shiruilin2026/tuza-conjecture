// Exact reduction to book supports for the full residual family. C++17.
// Uses the input's books.cpp, exact.cpp for group masks and recurrences.
// Inputs have at most ten vertices. Run ./pure 10 graph in the graph mask directory.
#define main unused_book_main
#include "books.cpp"
#undef main
using Count=long long;
map<string,Count> out;
int b, chosen[12],which[E];
int optimum;
M allSupport;
int hit(M const* fam,int num, M del=0){
    int start=0;while(start<num && (fam[start]&del))++start;
    if(start==num)return 0;
    int ans=num-start;
    for(M v=fam[start];v;v&=v-1)ans=min(ans,1+hit(fam+start+1,num-start-1,del|(v&-v)));
    return ans;
}
int matchBooks(M const* proj,int num, M used=0){
    int ans=0;
    for(int j=0;j<num;++j)if(!(proj[j]&used))ans=max(ans,1+matchBooks(proj+j+1,num-j-1,used|proj[j]));
    return ans;
}
void check(){
    M sp=0;M t[120],q[120],U=0,ar[120],ac=0,all=0;
    int h=0;
    for(int i=0;i<b;++i){
        auto &g=groups[chosen[i]];
        M v=g.support^g.base; sp|=v;
        for(;v;v&=v-1)which[idx(v)]=i;
    }
    for(int i=0;i<nt;++i){
        M x=triangles[i];if(x&~sp)continue;
        M v=0;
        for(M z=x;z;z&=z-1)v|=bit(which[idx(z)]);
        if(pop(v)!=3)continue;
        t[h]=x;q[h++]=v;U|=v;ac|=x;
    }
    if(pop(U)!=b)return;
    out["all_active"]++;
    if(!optimum){
        // First check if just triangles already outperform the books.
        int nu=pack(allSupport);
        optimum=(3*nu>4*b)?-1:(high(allSupport)==4*b?nu:-1);
        out["active_masks"]++;
    }
    if(optimum<0)return;
    int d=optimum-b;
    int cost=hit(t,h),mt=matchBooks(q,h),best=h;
    for(int i=0;i<h;++i){
        int m=0;for(int j=0;j<h;++j)if(q[i]&q[j])ar[m++]=t[j];
        best=min(best,hit(ar,m));
    }
    ++out["valid"]; ++out["b"+to_string(b)+"_d"+to_string(d)+"_k"+to_string(mt)+"_tau"+to_string(cost)+"_loc"+to_string(best)];
    assert(mt<=d);
    if(best>=5 || cost>=5*d){
       auto &c=out["interesting"];
       if(c++<12 || best>5 || cost>5*d){
         cout<<"order "<<n<<" mask "<<allSupport<<" b "<<b<<" d "<<d<<" k "<<mt<<" cost "<<cost<<" local "<<best<<" family";
         for(int i=0;i<b;++i)cout<<" "<<groups[chosen[i]].support;
         cout<<" residual";for(int i=0;i<h;++i)cout<<" "<<t[i];cout<<endl;
       }
    }
}
void decompose(M m,int lev){
    if(!m){out["decompositions"]++;check();return;}
    if(optimum<0)return;
    // Every remaining support is a union of books, so each vertex has degree 0 or >=2.
    unsigned one=0,many=0;
    for(M f=m;f;f&=f-1){unsigned uv=vpair[idx(f)];many|=one&uv;one|=uv;}
    if(one&~many)return;
    // The least edge must occur in precisely one of the remaining books.
    for(int g:at[idx(m)]){
        if(g<nt || (groups[g].support&~m))continue;
        chosen[lev]=g;
        decompose(m^groups[g].support,lev+1);
    }
}
void process(M mask){
    if(pop(mask)%5||pop(mask)<15)return;
    b=pop(mask)/5;
    ++out["sizes"];
    unsigned one=0,many=0;M uni=0;
    for(M v=mask;v;v&=v-1){unsigned uv=vpair[idx(v)];many|=one&uv;one|=uv;}
    if(many!=(1u<<n)-1)return;
    for(int i=0;i<nt;++i)if(!(triangles[i]&~mask))uni|=triangles[i];
    if(uni!=mask)return;
    ++out["support_tests"];
    optimum=0;allSupport=mask;
    decompose(mask,0);
}
int main(int argc,char**argv){
    int mx=argc>1?stoi(argv[1]):10;
    string prefix=argc>2?argv[2]:"graph";
    assert(1<=mx&&mx<=10);
    for(n=1;n<=mx;++n){
        init(n);groupsInit(n);out.clear();
        ifstream in(prefix+"."+to_string(n));if(!in)return 2;
        M x;long long seen=0;
        while(in>>x){process(x);if(++seen%500000==0)cerr<<n<<" "<<seen<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;}
        cout<<"N="<<n<<" seen="<<seen;for(auto &p:out)cout<<" "<<p.first<<"="<<p.second;
        cout<<" seconds="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
}
