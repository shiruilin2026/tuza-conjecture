// For an intersecting system of rainbow triangles with each color used at
// most twice, any need for five forces K6 minus an edge and a disjoint
// color pair. This pair is impossible for the two-spoke book system.
#define USE_EXACT_AS_LIBRARY
#include "exact.cpp"
int mate[45],tests=0;
M g,gs[120],edgeList[15];
long long assignments=0,good=0,failed=0,excluded=0;
unsigned endpoints[45];
bool cut(M *p,int n,int cost,M paid=0){
 int j=0;while(j<n&&(p[j]&paid))j++;
 if(j>=n)return true;
 if(!cost)return false;
 for(M x=p[j];x;x&=x-1)if(cut(p+j+1,n-j-1,cost-1,paid|(x&-x)))return true;
 return false;
}
void trial(){
 ++assignments;
 M acts[120],linked[120],u=0;
 int h=0;
 for(int i=0;i<tests;i++){
   M t=gs[i],z=0;
   for(M a=t;a;a&=a-1)if(mate[idx(a)]!=idx(a))z|=bit(mate[idx(a)]);
   if(t&z)continue;
   for(int j=0;j<h;++j)if(!(t&linked[j]))return;
   u|=t;acts[h]=t;linked[h++]=t|z;
 }
 if(u!=g)return;
 ++good;
 if(cut(acts,h,4))return;
 // K6 minus an edge is 2-connected, so no gluing at a cutvertex occurred.
 if(pop(g)==14 && g<(1ULL<<15)){
    for(M x=g;x;x&=x-1)if(!(endpoints[idx(x)]&endpoints[mate[idx(x)]])){
       ++excluded;return;
    }
 }
 ++failed;
 if(failed<=3){
  cout<<"failure g="<<g<<" pairing";
  for(M x=g;x;x&=x-1)if(mate[idx(x)]>=idx(x))cout<<" "<<idx(x)<<","<<mate[idx(x)];
  cout<<endl;
 }
}
void pairup(M x,int single){
 if(!x){trial();return;}
 int a=idx(x); x^=bit(a);
 if(single){mate[a]=a;pairup(x,0);}
 for(M v=x;v;v&=v-1){
   int b=idx(v);mate[a]=b;mate[b]=a;pairup(x^bit(b),single);
 }
}
int main(){
 for(int n=3;n<=9;n++){
   init(n);for(int i=1;i<n;i++)for(int j=0;j<i;j++)endpoints[idx(edge(i,j))]=bit(i)|bit(j);ifstream in("graph."+to_string(n));assert(in.good());
   int kept=0;
   while(in>>g){
    if(pop(g)<13||pop(g)>14)continue;
    Family f(g);if(f.uni!=g||cover(g)<5)continue;
    unsigned all=0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++)if(g&edge(i,j))all|=bit(i)|bit(j);
    if(all!=bit(n)-1)continue;
    ++kept;tests=f.len;copy(f.tr,f.tr+tests,gs);
    pairup(g,14-pop(g));
   }
   cout<<"n="<<n<<" candidate masks="<<kept<<" cumulative pairings="<<assignments<<" intersecting full support="<<good<<" excluded="<<excluded<<" failures="<<failed<<endl;
 }
 return failed?1:0;
}
