#include <algorithm>
#include <vector>
#include <cstdint>
#include <iostream>
#include <string>
#include <cassert>
using namespace std;
constexpr int n=9;
int N[n];
int bit(int x){return __builtin_ctz(x);}
int pop(int x){return __builtin_popcount(x);}
bool wke(){
    const int T=1<<n;int mm[T]={};
    for(int S=1;S<T;S++){
       int x=bit(S),U=S^(1<<x);
       mm[S]=mm[U];
       for(int t=U&N[x];t;t&=t-1) mm[S]=max(mm[S],1+mm[U^(t&-t)]);
    }
    for(int U=1;U<T;U++){
       int k=n-pop(U),K=0;
       if(k>mm[T-1])continue;
       bool ok=true;
       for(int i=U;i;i&=i-1){
           int j=N[bit(i)]&U;
           if(j&(j-1)){ok=false;break;}
           K|=j;
       }
       if(ok&&pop(K)/2+mm[T-1-K]>=k)return true;
    }
    return false;
}
int main(){
    string labels="abcdrstuv";
    for(int incomplete:{0,1}){
       vector<pair<int,int>> edges;
       int idx[9][9]={};
       for(int j=4;j<=7;j++)for(int i=0;i<j;i++){
           idx[i][j]=idx[j][i]=edges.size();
           edges.push_back({i,j});
       }
       assert(edges.size()==22);
       vector<vector<int>> perms;
       int p[]={0,1,2,3,4,5,6,7};
       do {
          if(incomplete&&max(p[0],p[1])>1)continue;
          do{
             vector<int> b;
             for(auto [x,y]:edges)b.push_back(1<<idx[p[x]][p[y]]);
             perms.push_back(b);
          }while(next_permutation(p+4,p+8));
       }while(next_permutation(p,p+4));
       vector<bool> seen(1<<22);
       int all=0,good=0,hard=0;
       for(int mask=0;mask<1<<22;mask++){
          if(seen[mask])continue;
          all++;
          for(auto &b:perms){
             int t=0;
             for(int y=mask;y;y&=y-1)t|=b[bit(y)];
             seen[t]=true;
          }
          fill(N,N+n,0);
          auto add=[&](int x,int y){N[x]|=1<<y;N[y]|=1<<x;};
          for(int i=0;i<4;i++){
             add(i,8);
             for(int j=0;j<i;j++)if(!incomplete||j!=0||i!=1)add(i,j);
          }
          for(int y=mask;y;y&=y-1){
             auto [i,j]=edges[bit(y)];add(i,j);
          }
          bool fail=false;
          for(int i=4;i<8;i++)if(pop(N[i])<2)fail=true;
          if(fail)continue;
          for(int x=0;x<9;x++)for(int y=x+1;y<9;y++)if((N[x]>>y&1)&&pop(N[x])==2&&pop(N[y])==2&&(N[x]&N[y]))fail=true;
          if(fail)continue;
          good++;
          if(wke())continue;
          hard++;
          string s;
          for(int i=0;i<n;i++){
              for(int j=i+1;j<n;j++)if(N[i]>>j&1){s+=labels[i];s+=labels[j];}
              s+=labels[i];s+="w";
          }
          cout<<4<<" "<<s<<"\n";
       }
       cerr<<incomplete<<" all="<<all<<" min2="<<good<<" noWKE="<<hard<<endl;
    }
}
