// 2026-12-12. Exact screening of both private-first inequalities.
// Uses supplied graph generator and exact packing and covering routines.
// c++ -std=c++17 -O3 graphs.cpp -o graphs && ./graphs 10 graph
// c++ -std=c++17 -O3 check_private.cpp -o check_private && ./check_private 10 graph
#define USE_EXACT_AS_LIBRARY
#include "exact.cpp"
using U=uint64_t;
struct Counts{
 U all=0, atomic=0, covers=0, screened=0, dense=0, half=0, shortp=0, improve=0, bad=0, tight=0, unusual=0,
   near=0, nearloss=0, nearg=0, atypall=0, anybad=0, allbad=0;
};
M cut_masks[1<<9];
struct Solver {
 int n,t;
 M G,C=0;
 Family f;
 M priv[120];
 int np=0,besta=0,q=0,cut=0;
 int bad_graph=0, unusual_graph=0, near_graph=0, covers_graph=0;
 Counts& cnt;
 Solver(int order,M g,Counts& c):n(order),G(g),f(g),cnt(c){}
 bool atomic(){
  // Every vertex and edge must occur; all triangles must be joined by edge contacts.
  if(!f.len || f.uni!=G)return false;
  for(int i=0;i<n;i++){
   bool has=false;
   for(int j=0;j<n;j++)if(j!=i && (G&edge(i,j))){has=true;break;}
   if(!has)return false;
  }
  M seen=f.tr[0],old=0;
  while(seen!=old){
   old=seen;
   for(int i=0;i<f.len;i++)if(seen&f.tr[i])seen|=f.tr[i];
  }
  return seen==G;
 }
 bool private_at_least(M remaining,M eligible,int need){
  if(need<=0)return true;
  if(pop(eligible)<need || pop(remaining&~C)<2*need)return false;
  M branch=0;int smallest=9,useful=0;
  for(M x=eligible;x;x&=x-1){
   int k=idx(x),choices=0;
   for(int j=0;j<ne[k];j++){
    M u=edges[k][j];if(!(u&~remaining)&&pop(u&C)==1)choices++;
   }
   if(choices){useful++;if(choices<smallest){smallest=choices;branch=x&-x;}}
  }
  if(useful<need)return false;
  int k=idx(branch);
  for(int j=0;j<ne[k];j++){
   M u=edges[k][j];
   if(!(u&~remaining)&&pop(u&C)==1&&private_at_least(remaining^u,eligible^branch,need-1))return true;
  }
  return useful>need&&private_at_least(remaining,eligible^branch,need);
 }
 void dfs(int start,int k,M used){
  if(besta>cut || k+np-start<besta)return;
  if(k>besta){besta=k;q=0;}
  if(k==besta && k<=cut)q=max(q,k+pack(G^used));
  for(int j=start;j<np && k+np-j>=besta && besta<=cut;j++)
   if(!(used&priv[j]))dfs(j+1,k+1,used|priv[j]);
 }
 void check(M c){
  cnt.covers++; covers_graph++;
  C=c;np=0;besta=q=0; cut=(t+1)/2;
  M greedy=0;
  for(int i=0;i<f.len;i++)if(pop(f.tr[i]&c)==1){
   priv[np++]=f.tr[i];
   if(!(greedy&f.tr[i]))greedy|=f.tr[i];
  }
  if(pop(greedy)/3>cut||private_at_least(G,C,cut+1)){cnt.screened++;return;}
  dfs(0,0,0);
  if(besta>cut){cnt.screened++;return;}
  if(2*besta<=t){cnt.half++;if(2*besta<t)cnt.shortp++;if(q>besta)cnt.improve++;}
  int gap=2*q-t;
  if(gap<0){
   if(cnt.bad++<5)cout<<"violation n "<<n<<" G "<<G<<" C "<<C<<" tau "<<t<<" a "<<besta<<" q "<<q<<endl;
   bad_graph++;
  }
  if(gap==0){
   cnt.tight++;
   if(!((n==4||n==5)&&pop(G)==n*(n-1)/2)){
    if(cnt.unusual++<5)cout<<"new equality n "<<n<<" G "<<G<<" C "<<C<<" tau "<<t<<" a "<<besta<<" q "<<q<<endl;
    unusual_graph++;
   }
  }
  if(gap==1){
   cnt.near++;near_graph++;
   if(q<pack(G)){
    if(cnt.nearloss++<5)cout<<"near loss n "<<n<<" G "<<G<<" C "<<C<<" tau "<<t<<" a "<<besta<<" q "<<q<<" nu "<<pack(G)<<endl;
   }
  }
 }
 void covers(M m,M blocked,M c,int left){
  if(left!=cover(m))return;
  if(!left){check(c);return;}
  M branch=0;int best=4;
  for(int i=0;i<f.len;i++){
   M z=f.tr[i];
   if(z&c)continue;
   M allowed=z&~blocked;
   if(!allowed)return;
   if(pop(allowed)<best){branch=allowed;best=pop(allowed);}
  }
  for(M x=branch;x;x&=x-1){
   M e=x&-x;
   covers(m^e,blocked,c|e,left-1);
   blocked|=e;
  }
 }
 void go(){
  if(!atomic())return;
  cnt.atomic++;
  int max_nonbip=0;
  for(int l=5;l<=n;l+=2)max_nonbip=max(max_nonbip,l+(l/2)*(n-l)+(n-l)*(n-l)/4);
  int mc=0;
  if(pop(G)>max_nonbip)
   for(int i=1;i<(1<<(n-1));i++)mc=max(mc,pop(G&cut_masks[i]));
  if(mc>max_nonbip){
   // Every maximum triangle-free subgraph is bipartite.
   // A shortest odd cycle has length l >= 5 and no chords.
   // Each outside vertex sees at most floor(l/2) cycle vertices.
   // The outside triangle-free graph has at most floor((n-l)^2/4) edges.
   // Every maximum cut of a connected graph induces a connected
   // crossing graph (otherwise flip a crossing component), hence
   // fixing vertex n-1 gives a single representative per cover.
   cnt.dense++;t=pop(G)-mc;
   for(int i=1;i<(1<<(n-1));i++)if(pop(G&cut_masks[i])==mc)check(G&~cut_masks[i]);
  }else{
   t=cover(G);covers(G,0,0,t);
  }
  assert(covers_graph);
  if(near_graph)cnt.nearg++;
  if(unusual_graph==covers_graph)cnt.atypall++;
  if(bad_graph)cnt.anybad++;
  if(bad_graph==covers_graph)cnt.allbad++;
 }
};
int main(int argc,char**argv){
 int max_n=argc>1?stoi(argv[1]):10;assert(3<=max_n&&max_n<=10);
 string prefix=argc>2?argv[2]:"graph";
 for(int n=argc>3?stoi(argv[3]):3;n<=max_n;n++){
  for(int x=1;x<(1<<(n-1));x++){
   cut_masks[x]=0;
   for(int j=1;j<n;j++)for(int i=0;i<j;i++)if(((x>>i)^(x>>j))&1)cut_masks[x]|=edge(i,j);
  }
  init(n);Counts cnt;M g;
  ifstream input(prefix+"."+to_string(n));assert(input);
  while(input>>g){
   cnt.all++;Solver(n,g,cnt).go();
   if(cnt.all%250000==0 || (n==10 && cnt.all>12000000 && cnt.all%1000==0))
    cerr<<"n="<<n<<" graph="<<cnt.all<<" kept="<<cnt.atomic<<" covers="<<cnt.covers
        <<" half="<<cnt.half<<" improved="<<cnt.improve<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  cout<<"n "<<n<<" input "<<cnt.all<<" atomic "<<cnt.atomic<<" covers "<<cnt.covers
      <<" dense "<<cnt.dense<<" half "<<cnt.half<<" shortp "<<cnt.shortp<<" improved "<<cnt.improve<<" screened "<<cnt.screened<<" fail "<<cnt.bad<<" any "<<cnt.anybad
      <<" all "<<cnt.allbad<<" eq "<<cnt.tight<<" unclassified "<<cnt.unusual
      <<" all-unclassified "<<cnt.atypall<<" near "<<cnt.near
      <<" near graphs "<<cnt.nearg<<" near loss "<<cnt.nearloss<<endl;
 }
}
