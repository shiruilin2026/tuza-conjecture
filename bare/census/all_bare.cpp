// The supplied exact.cpp is used for numerical optima, not for the structural tests below.
// Compile with c++ -std=c++17 -O3 all_bare.cpp -o all_bare
#define USE_EXACT_AS_LIBRARY
#include "exact.cpp"
#include <set>
#include <tuple>
#include <numeric>

int N;
M incident[45], vstar[10];
struct Scan {
 M graph;
 int n;
 std::set<M> red_masks;
 std::vector<M> groups;
 bool every_bare=true;
 long long paths=0;
 M first_bare=0;
 // Each decision either deletes an edge as red or packs one of the triangles
 // containing it. Stop at a certified maximum and check red independence.
 void visit(M g, M red, M blocked, int p) {
   if (!p) {
     if (g&blocked) {every_bare=false;return;}
     for(M h=g;h;h&=h-1)if (incident[idx(h)]&g){every_bare=false;return;}
     paths++;
     red_masks.insert(red|g);
     first_bare=red|g;
     return;
   }
   if (pop(g)<3*p||pack(g)<p)return;
   Family f(g);
   M unneeded=g&~f.uni;
   if (unneeded & blocked){every_bare=false;return;}
   for(M h=unneeded;h;h&=h-1) {
     if (incident[idx(h)]&unneeded){every_bare=false;return;}
     blocked|=incident[idx(h)];
   }
   red|=unneeded;
   g=f.uni;
   int v=idx(g),m=100;
   for (M h=g;h;h&=h-1) {
     int a=idx(h); int x=2*f.deg[a]+int(!(bit(a)&blocked));
     if (x<m) v=a,m=x;
   }
   if (pop(g)>3*p && pack(g^bit(v))>=p) {
     if (bit(v)&blocked)every_bare=false;
     else visit(g^bit(v),red|bit(v),blocked|incident[v],p);
   }
   // If no unused edges remain, any maximum uses this whole support.
   if(pop(g)==3*p) {paths++;red_masks.insert(red);first_bare=red;return;}
   for (int i=0;i<ne[v];i++) {
     M t=edges[v][i]; if(t&~g)continue;
     visit(g^t,red,blocked,p-1);
   }
 }
 int reddef(M mask) {
    // Minimum number of red labels of contacts not crossing in a bipartition.
    int best=45;
    for(int s=0;s<(1<<(N-1));s++) {
       M cut=0;
       for (int z=s;z;z&=z-1)cut^=vstar[idx(z)];
       best=min(best,pop(mask&~cut));
       if(best==0)return 0;
    }
    return best;
 }
};
int main(int argc, char**argv){
  int nmax=argc>=2?stoi(argv[1]):9;
  for (N=1;N<=nmax;N++){
    init(N); fill(vstar,vstar+N,0);
    for (int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j)vstar[i]|=edge(i,j);
    ifstream gfile("graph."+to_string(N)); if(!gfile.good())return 2;
    M mask;
    long long processed=0,any=0,all=0,redcount=0,bad=0,mandatory=0,allbad=0,allmandatory=0, large=0, alllarge=0;
    long long full=0,good=0,pairwise=0, doubleall=0;
    int a=0,b=1,c=0,d=1;
    M ex=0,ey=0;
    while(gfile>>mask){
      processed++;
      int n=pack(mask);if(!n)continue;
      Family f(mask);
      M h=f.uni;
      fill(incident,incident+E,0);
      for(int i=0;i<f.len;i++) {
         M t=f.tr[i];
         for(M z=t;z;z&=z-1)incident[idx(z)]|=(t^(z&-z));
      }
      Scan s{h,n};
      s.visit(h,0,0,n);
      if(s.red_masks.empty()) continue;
      any++;
      int t=cover(h);
      if(t*b>a*n) a=t,b=n,ex=mask;
      if(s.every_bare) {
        all++;
        if(t*d>c*n)c=t,d=n,ey=mask;
        // Only check the rigidity test once a first bare support exists.
        for (int i=0;i<f.len;i++)for(int j=0;j<i;j++){
          M x=f.tr[i],y=f.tr[j];
          if(x&y)assert(pack(h&~(x|y))+1<n);
        }
      }
      int min_bad=45,max_bad=0;
      redcount+=s.red_masks.size();
      for (auto red:s.red_masks) {
        int r=s.reddef(red);
        min_bad=min(min_bad,r);max_bad=max(max_bad,r);
        assert(3*t<=6*n+3*r);
        if(s.every_bare)for (auto rr:s.red_masks)assert(t<=pop(h&~(red|rr)));
      }
      if(max_bad>0)bad++,allbad+=s.every_bare;
      if(min_bad>0) {
        if(mandatory<3)cout<<" odd residual forced "<<N<<" "<<mask<<" n="<<n<<" t="<<t<<" sample="<<s.first_bare<<" all="<<s.every_bare<<endl;
        mandatory++; allmandatory+=s.every_bare;
      }
      if(2*t>3*n)large++,alllarge+=s.every_bare;
      if(h==mask && s.every_bare) {
        full++;
        bool ok=true;
        for(M z=h;z;z&=z-1)if(f.deg[idx(z)]<2)ok=false;
        if(ok) {
           good++;
           if(pop(h)>3*n){
             if(doubleall<4)cout<<" q=0 triangular irredundant nondecomposition "<<N<<" "<<h<<" n="<<n<<" t="<<t<<" sample="<<s.first_bare<<endl;
             doubleall++;
           }
        }
      }
    }
    cout<<"n="<<N<<" total="<<processed<<" any_bare="<<any<<" all_bare="<<all<<" supports="<<redcount<<" any_odd="<<bad<<" forced_odd="<<mandatory<<" all_any_odd="<<allbad<<" all_forced_odd="<<allmandatory<<" max="<<a<<"/"<<b<<" at "<<ex<<" all_max="<<c<<"/"<<d<<" at "<<ey<<" gt1.5="<<large<<" all_gt1.5="<<alllarge<<" full_all="<<full<<" delta2="<<good<<" nondecomp="<<doubleall<<endl;
  }
}
