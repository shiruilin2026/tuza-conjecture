// c++ -std=c++17 -O3 books.cpp -o books
// ./books 9 graph
// Requires files from graphs.cpp; uses exact.cpp for pack and cover only.
#define USE_EXACT_AS_LIBRARY
#include "exact.cpp"
struct Group {
 M support,base,closing,faces[2];
};
vector<Group> groups;
vector<int> at[E];
Entry hcache[SZ];
unsigned long long hnodes,tot,opt,can,better,weak,full,price,loss,profile;
struct Row{
 int p,d;array<int,15> seq;
};
vector<Row> rows;
unsigned vpair[E];
inline int ceilingScore(M m){
 unsigned odd=0;for(M k=m;k;k&=k-1)odd^=vpair[idx(k)];
 return pop(m)-__builtin_popcount(odd)/2;
}
void groupsInit(int n){
 for(int i=0;i<n;i++)for(int j=0;j<i;j++)vpair[idx(edge(i,j))]=(1u<<i)|(1u<<j);
 groups.clear();for(auto &list:at)list.clear();
 for(int j=0;j<nt;j++)groups.push_back({triangles[j],triangles[j],0,{0,0}});
 for(int u=0;u<n;u++)for(int v=u+1;v<n;v++)for(int x=0;x<n;x++)for(int y=x+1;y<n;y++){
  if(x==u||x==v||y==u||y==v)continue;
  M base=edge(u,v),cl=edge(x,y),fu=edge(u,x)|edge(u,y)|cl,fv=edge(v,x)|edge(v,y)|cl;
  groups.push_back({(base|fu|fv)^cl,base,cl,{fu,fv}});
 }
 for(int i=0;i<int(groups.size());i++)for(M k=groups[i].support;k;k&=k-1)at[idx(k)].push_back(i);
}
int high(M m) {
 if(!m)return 0;
 auto &z=findEntry(hcache,m);if(z.key==m)return z.val;
 hnodes++;
 int b=idx(m),v=0,bound=ceilingScore(m);
 for(int i:at[b]){
  const auto &g=groups[i];if(g.support&~m)continue;
  int val=(g.closing?4:3)+high(m^g.support);
  if(val>v){v=val;if(v==bound)break;}
 }
 if(v<bound&&v<pop(m)-1)v=max(v,high(m^bit(b)));
 z={m,v};return v;
}
// Small branch-and-reduce on the book faces missing from this core.
int stab(M *faces,int n,M paid) {
 int i=0;while(i<n&&(faces[i]&paid))i++;
 if(i==n)return 0;
 int best=n-i;
 for(M k=faces[i];k;k&=k-1)best=min(best,1+stab(faces+i+1,n-i-1,paid|(k&-k)));
 return best;
}
M inputGraph;array<int,15> seq;
int most,minprice,minp,leastD,leastgroups;
void listAll(M m,int need,int p,M core){
 if(!need){
  M faces[30];int f=0;
  for(int j=0;j<p;j++){
   const auto &g=groups[seq[j]];
   if((g.closing&inputGraph)&&!(g.closing&core))for(M t:g.faces)if(!(core&t))faces[f++]=t;
  }
  int d=stab(faces,f,0);
  tot++;
  if(p>most|| (p==most&&d<leastD))most=p,leastD=d;
  leastgroups=min(leastgroups,p);
  if(3*p-d<minprice||(3*p-d==minprice&&p<minp))minprice=3*p-d,minp=p;
  rows.push_back({p,d,seq});
  return;
 }
 assert(m);
 int b=idx(m);
 if(ceilingScore(m^bit(b))>=need && high(m^bit(b))==need)listAll(m^bit(b),need,p,core);
 for(int i:at[b]){
  const auto &g=groups[i];if(g.support&~m)continue;
  int rem=need-(g.closing?4:3);
  if(ceilingScore(m^g.support)<rem||high(m^g.support)!=rem)continue;
  seq[p]=i;
  listAll(m^g.support,rem,p+1,core|g.base);
 }
}


struct Stats{
 unsigned long long systems=0,books=0,singles=0,contacts=0,heavy=0,closed=0,regular=0,fans=0,blocks=0,residual=0,triples=0,loads=0,totalFull=0;
 void write()const{cout<<" secondary="<<systems<<" singles="<<singles<<" books="<<books<<" ordinary_contacts="<<contacts<<" strong="<<heavy<<" closed="<<closed<<" regular="<<regular<<" fans="<<fans<<" with_blocks="<<blocks<<" families_with_residual="<<residual<<" triples="<<triples<<" full_contacts="<<totalFull<<" release_sources="<<loads;}
};
Stats st;
ofstream rare;
int n;
void summarize(const Row &r,int nu,int tau){
 st.systems++;
 M singles[15],spokes[15],exterior=0,occupied=0,augment=0,allSp=0,blue=0,blocks=0,closings=0;
 M base[15],cl[15],blockMasks[15];int ns=0,nb=0,nk=0;
 for(int i=0;i<r.p;i++)occupied|=groups[r.seq[i]].support;
 for(int i=0;i<r.p;i++){
  const auto &g=groups[r.seq[i]];
  if(!g.closing){singles[ns++]=g.support;blue|=g.support;st.singles++;continue;}
  st.books++;
  if(g.closing&inputGraph&~(occupied|augment))blockMasks[nk++]=g.support|g.closing,blocks|=g.support|g.closing,augment|=g.closing;
  else {
   M sp=g.support^g.base;base[nb]=g.base;cl[nb]=g.closing;spokes[nb++]=sp;allSp|=sp;
   closings|=g.closing&inputGraph;
  }
 }
 if(blocks)st.blocks++;
 blue|=allSp;
 exterior=inputGraph&~(occupied|augment);
 int ct[E]={};M lst[E]={};
 for(int i=0;i<nt;i++){
  M t=triangles[i];if(t&~inputGraph)continue;
  if(pop(t&exterior)==1&&pop(t&blue)==2){
   assert(t&(blue^allSp));st.contacts++;
   for(M b=t&blue;b;b&=b-1)ct[idx(b)]++,lst[idx(b)]|=t&exterior;
  }
 }
 // Distinct tips correspond to distinct contacts on a given edge.
 bool save=false;int strong=0,fans=0,closed=0;M hEdges=0,fanShort=0;
 for(int j=0;j<ns;j++){
  M S=singles[j],b[3];int k=0;for(M h=S;h;h&=h-1)b[k++]=h&-h;
  sort(b,b+3,[&](M a,M d){return ct[idx(a)]>ct[idx(d)];});
  if(ct[idx(b[0])]<3)continue;
  if(ct[idx(b[1])]<2){
    if(ct[idx(b[1])]==1 && ct[idx(b[2])]==1){
      assert(lst[idx(b[1])]==lst[idx(b[2])]);st.fans++;fans++;fanShort|=b[1]|b[2];
    }
    continue;
  }
  st.heavy++;strong++;hEdges|=b[2];
  M h=b[2];assert(!ct[idx(h)]);
  if(closings&h){st.closed++;closed++;save=true;}
  bool regular=false;
  for(int i=0;i<nt;i++){
    M t=triangles[i];if(!(t&h)||pop(t&allSp)!=2)continue;
    int books=0;for(int a=0;a<nb;a++)books+=bool(t&spokes[a]);
    regular|=books==2;
  }
  if(regular){st.regular++;save=true;}
 }
 M inputs=closings&(allSp|blocks),released=0,left=inputs;
 for(int j=0;j<nb;j++)if(left&cl[j]){
   released|=base[j];left^=cl[j];st.loads++;
 }
 assert(!left);
 M fullBlue=blue|released,fullRed=exterior|(blocks&~inputs);
 M booked=0,paid=0;int chosen=0,remaining=0;
 M triples[120];
 for(int i=0;i<nt;i++){
  M t=triangles[i];if(t&~inputGraph)continue;
  if(pop(t&fullRed)==1&&pop(t&fullBlue)==2){
   assert(t&(blue^allSp));
   assert(!(t&hEdges));
   if(t&fanShort)assert((t&exterior)&&pop(t&blue)==2);
   st.totalFull++;
  }
  int countH=pop(t&hEdges);
  if(countH>=2)assert(countH==2 && !(t&(allSp|blocks)));
  if(countH==1 && (t&blocks))assert(!(t&allSp));
  if(t&~allSp)continue;
  M touched=0;
  for(int j=0;j<nb;j++)if(t&spokes[j])touched|=bit(j);
  if(pop(touched)!=3)continue;
  triples[remaining++]=t;
  if(touched&booked)continue;
  booked|=touched;chosen++;paid|=t;
  for(M k=touched;k;k&=k-1){
    int j=idx(k);M e=t&spokes[j];
    M opp=0;
    for(int l=0;l<nt;l++){
     M y=triangles[l];
     if((y&base[j])&&!(y&e)&&!(y&~(spokes[j]|base[j])))opp|=y&spokes[j];
    }
    assert(pop(opp)==2);
    paid|=opp;
  }
 }
 st.triples+=remaining;st.residual+=remaining>0;
 assert(pop(paid)==9*chosen&&chosen<=nu-r.p);
 for(int i=0;i<remaining;i++)assert(triples[i]&paid);
 int a=nb+nk,ell=ns-strong-fans,d=nu-r.p;
 assert(3*r.p-2*a+r.d+9*d>=tau);
 assert(8*tau<=4*(5*r.p+a-r.d)-fans);
 assert(8*tau<=4*(5*r.p+a)-2*ell-fans-4*closed);
 if(!save)assert(tau<=2*r.p-a+r.d+9*d+ell+fans+closed);
 assert(4*(33*nu-13*tau)>=24*d+fans+4*closed);


 if(save){
  rare<<n<<" "<<inputGraph<<" "<<r.p<<" "<<r.d;
  for(int j=0;j<r.p;j++)rare<<" "<<groups[r.seq[j]].support;
  rare<<"\n";
 }
}


int main(int argc,char**argv){
 int limit=argc>1?stoi(argv[1]):8;
 string prefix=argc>2?argv[2]:"graph";
 assert(limit>=1&&limit<=9);
 rare.open("rare.txt");
 ofstream table("score_profiles.tsv");
 table<<"order\tnu\ttau\tu\tw\tD0\tp\ta\tD\tgraphs\n";
 for(n=1;n<=limit;n++){
  init(n);groupsInit(n);tot=opt=can=better=weak=full=price=loss=profile=0;
  st={};
  int count=0;
  ifstream file(prefix+"."+to_string(n));if(!file.good())return 2;
  map<array<int,8>,long long> histogram;
  while(file>>inputGraph){
   count++;
   most=-1;minprice=minp=leastD=leastgroups=999;
   rows.clear();
   int C=high(inputGraph);
   listAll(inputGraph,C,0,0);
   int t=cover(inputGraph),nu=pack(inputGraph);
   int u=most,w=C-3*u,p=minp,a=C-3*p,D=3*p-minprice,s=p-a;
   assert(!rows.empty()&&u<=nu&&p<=u&&s>=0&&D>=0);
   assert(t<=3*u-2*w+leastD);
   assert(2*t<=5*p+a-D);
   assert(10*t<=25*p+5*a-s);
   assert(D>=leastD-3*(u-p));
   assert(t==0||13*t<33*nu);
   histogram[{nu,t,u,w,leastD,p,a,D}]++;
   price+=p!=leastgroups;
   loss+=p!=u;
   better+=D>0;
   full+=u<nu;
   for(auto &row:rows){
    if(row.p==u)can++;
    if(row.p==leastgroups)summarize(row,nu,t);
   }
   if(count%20000==0)cerr<<"order="<<n<<" graphs="<<count<<" systems="<<tot<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  for(auto &row:histogram){table<<n;for(int a:row.first)table<<"\t"<<a;table<<"\t"<<row.second<<"\n";}
  table.flush();rare.flush();
  cout<<"order="<<n<<" graphs="<<count<<" maximum_score_families="<<tot<<" maximum_group_families="<<can;
  st.write();
  cout<<" graphs_u_below_nu="<<full<<" graphs_p_below_u="<<loss<<" graphs_p_above_min="<<price<<" graphs_D_positive="<<better<<" DP_states="<<hnodes<<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
 return 0;
}
