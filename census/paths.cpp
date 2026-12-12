// Tight and one-below-tight triangle components, with no other edges,
// and a path on distinct vertices of the component. No assertion on
// near-tight graphs with extra edges is inferred from this test.
#define USE_EXACT_AS_LIBRARY
#include "exact.cpp"
using I=long long;
bool component(const Family& f,M m,int n){
 if(!f.len||f.uni!=m)return false;
 M left=f.tr[0],old;
 do {old=left;for(int j=1;j<f.len;++j)if(f.tr[j]&left)left|=f.tr[j];} while(old!=left);
 if(left!=m)return false;
 for(int a=0;a<n;a++){
    bool ok=false;
    for(int b=0;b<n;++b)if(a!=b&&(edge(a,b)&m))ok=true;
    if(!ok)return false;
 }
 return true;
}
// The packing search is exact, with a greedy success shortcut.
bool reach(M m,int k){
 if(k<=0)return true;
 if(pop(m)<3*k)return false;
 M g=m;int d=k;
 for(int i=0;i<nt;i++)if(!(triangles[i]&~g)){
   g^=triangles[i];if(!--d)return true;
 }
 return pack(m)>=k;
}
int main(int argc,char** argv){
 int hi=argc==2?stoi(argv[1]):10;assert(hi>=3&&hi<=10);
 for(int n=3;n<=hi;n++){
  init(n);M g,cuts[512]={}; int nc=1<<(n-1);
  for(int i=0;i<nc;i++)for(int a=0;a<n;a++)for(int b=0;b<a;b++)
    if(((i>>a)^(i>>b))&1)cuts[i]|=edge(a,b);
  ifstream file("graph."+to_string(n));assert(file.good());
  map<string,I> c;
  while(file>>g){
   ++c["inputs"];Family fam(g);if(!component(fam,g,n))continue;
   ++c["atomic"];
   int u=pop(g);
   // Each cut gives an upper bound on the minimum cover size.
   for(int i=1;i<nc;i++)u=min(u,pop(g&~cuts[i]));
   if(reach(g,(u+3)/2))continue;
   int t=cover(g),p=pack(g),l=2*p-t;
   if(l>1)continue;
   assert(l>=0);if(l==0)assert(classify(g)==0);
   c[l?"one":"tight"]++;
   int ma=0,ms=0,cc=0;
   for(int a=0;a<n;a++)for(int x=0;x<n;x++)if(a!=x&&(g&edge(a,x)))
    for(int b=0;b<n;b++)if(a!=b&&x!=b&&(g&edge(x,b))&&!(g&edge(a,b)))
     for(int y=0;y<n;y++)if(y!=a&&y!=x&&y!=b&&(g&edge(b,y)))
      for(int d=a+1;d<n;d++)if(d!=b&&d!=x&&d!=y&&(g&edge(y,d))&&!(g&edge(b,d))){
       M D=edge(a,x)|edge(x,b)|edge(b,y)|edge(y,d);
       int loss=p-pack(g^D);ma=max(ma,loss);
       if(!(edge(a,d)&g))ms=max(ms,loss);
       ++cc;c["paths"]++;
       if(loss)c["blocked"]++;
       if(loss>=2){if(!c["high"]++)cout<<"two-loss n="<<n<<" mask="<<g<<" nu="<<p<<" tau="<<t<<" path="<<a<<x<<b<<y<<d<<endl;}
       if(loss>=2&&!(edge(a,d)&g)){if(!c["ind_high"]++)cout<<"independent two-loss n="<<n<<" mask="<<g<<" nu="<<p<<" tau="<<t<<" path="<<a<<x<<b<<y<<d<<endl;}
       assert(loss<=2&&(l||!loss));
      }
   if(ma>0)++c["graphs_blocking"];
   if(ms>0)++c["graphs_ind_blocking"];
   if(cc)++c["graphs_with_path"];
   if(cc)cout<<"n="<<n<<" mask="<<g<<" nu="<<p<<" tau="<<t<<" paths="<<cc<<" maxloss="<<ma<<" indloss="<<ms<<endl;
  }
  cout<<"SUMMARY n="<<n;for(auto kv:c)cout<<" "<<kv.first<<"="<<kv.second;cout<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
}
