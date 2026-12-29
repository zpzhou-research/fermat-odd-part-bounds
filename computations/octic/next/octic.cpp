#include <array>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <iostream>
#include <fstream>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <cstdint>
#include <ctime>
static_assert(sizeof(int)>=4 && sizeof(long long)>=8);
using namespace std;
// Read local characteristic-polynomial tables and store prefixes.
int seq[]={1,2,3,4,5,6,7,8}, a[9]={1},B[9],b,c,d2,q2;
struct Node {int mask=0;int link[16]={};};
vector<Node> T={{},{}};
int add(int ix,int r){
 if(T[ix].link[r])return T[ix].link[r];
 int m=T.size();T[ix].mask|=1<<r;T[ix].link[r]=m;T.emplace_back();return m;
}
int load(string name){
 int root=T.size();T.emplace_back();ifstream f(name+".dat");int v[9];
 while(f>>v[1]){int n=root;for(int i=2;i<=8;i++){f>>v[i];assert(f);}for(int j:seq)n=add(n,v[j]);}
 assert(T[root].mask);return root;
}
long long cnt[10],pass,all;
int md(int x,int q){int r=x%q;return r<0?r+q:r;}
struct Choice{int r,u,v,w,y;};
unordered_map<int,vector<Choice>> cache;
const vector<Choice>& prod(int i,int j,int k,int l){
 int x=T[i].mask,y=T[j].mask,z=T[k].mask,w=T[l].mask;
 int key=x+(y<<16)+(z<<19)+(w<<24);
 auto& S=cache[key];
 if(S.empty()){
 for(int r=0;r<q2*105;r++)if((x>>(r%q2)&1)&&(y>>(r%3)&1)&&(z>>(r%5)&1)&&(w>>(r%7)&1))S.push_back({r,r%q2,r%3,r%5,r%7});
 assert(!S.empty());}
 return S;
}
// The degree-8 discriminant equals Res(P,P'). Require -7*Res to be a square.
constexpr int primes[]={11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131};
int invtab[132][132],qr[132][132];
void init(){
 for(int p:primes)for(int u=0;u<p;u++){
   qr[p][u*u%p]=1;
   for(int v=1;v<p;v++)if(u*v%p==1)invtab[p][u]=v;
 }
}
template<int p> bool discOK(){
 int X[9],Y[9],*u=X,*v=Y;
 for(int i=0;i<9;i++)X[i]=md(a[8-i],p);
 for(int i=0;i<8;i++)Y[i]=X[i+1]*(i+1)%p;
 int m=8,n=7,r=p-7;
 while(n){
  int g=invtab[p][v[n]];
  for(int i=m;i>=n;i--){
   int w=u[i]*g%p;
   for(int j=0;j<n;j++)u[i-n+j]=(u[i-n+j]-w*v[j]+p*p)%p;
  }
  int e=n-1;while(e>=0&&!u[e])--e;
  if(e<0)return true;
  if(m*n%2)r=(p-r)%p;
  for(int i=e;i<m;i++)r=r*v[n]%p;
  m=n;n=e;swap(u,v);
 }
 if(m%2)r=r*v[0]%p;
 return qr[p][r];
}
template<int j=0> bool allOK(){
 if constexpr (j==sizeof(primes)/sizeof(int))return true;
 else return discOK<primes[j]>()&&allOK<j+1>();
}
void finish(){
 if(!allOK())return;
 cout<<d2<<" "<<b<<" "<<c;for(int i=1;i<=8;i++)cout<<" "<<a[i];cout<<"\n";all++;
}
using Row=array<long long,6>;
Row weights[9];
long long center[9][9];
long long mult[9];
void centers(int t){
 mult[0]=1;
 for(int k=0;k<=8;k++){
   if(k>0)mult[k]=8*mult[k-1];
   center[k][k]=mult[k];
   for(int j=k-1;j>=0;j--){
    center[k][j]=center[k][j+1]*(8-j)*(-t)/((k-j)*8);
   }
 }
}
bool unram(int p){
 int m=p*p;
 for(int r=0;r<p;r++){
   int y=1,z=0;
   for(int i=1;i<=8;i++){z=(z*r+y)%p;y=(y*r+a[i])%m;}
   if(y%p==0 && z==0 && y%m)return false;
 }
 return true;
}
using ll=long long;
using Wide=__int128;
ll bscaled[9],factor[9][9],caps[9][4][9];
void load_bounds(int a,int b,int c){
 ifstream in("graeffe.dat");
 int A,B,C;
 in>>A>>B>>C;
 assert(in&&A==a&&B==b&&C==c);
 for(int n=4;n<=8;n++){
  for(int j=0;j<=n;j++)in>>factor[n][j];
  for(int k=0;k<4;k++)for(int j=0;j<=n;j++)in>>caps[n][k][j];
  assert(in);
 }
 bscaled[0]=1;
}
template<int n,int r> inline bool squareit(ll *x,ll *y,ll *bounds){
 y[0]=1LL<<(70-r);
 #pragma GCC unroll 8
 for(int j=n;j>=1;j--){
  Wide z=Wide(x[j])*x[j];
  #pragma GCC unroll 4
  for(int k=1;k<=min(n-j,j);k++)z+=(k%2?-2:2)*Wide(x[j-k])*x[j+k];
  Wide v=z/(Wide(1)<<r);
  if(v>bounds[j]||v< -bounds[j])return false;
  y[j]=ll(v);
 }
 return true;
}
template<int n> bool testprune(){
 ll x[9],y[9];
 #pragma GCC unroll 9
 for(int j=0;j<=n;j++){
  Wide v=Wide(bscaled[j])*factor[n][j]/(Wide(1)<<(3*j+16));
  assert(v< (Wide(1)<<60) && v> -(Wide(1)<<60));
  x[j]=ll(v);
 }
 return squareit<n,35>(x,y,caps[n][0])&&squareit<n,35>(y,x,caps[n][1])&&squareit<n,35>(x,y,caps[n][2])&&squareit<n,45>(y,x,caps[n][3]);
}
bool pruned(int n){
 switch(n){
 case 4:return !testprune<4>();
 case 5:return !testprune<5>();
 case 6:return !testprune<6>();
 case 7:return !testprune<7>();
 case 8:return !testprune<8>();
 } return false;
}

bool list_prefixes=false, selected=false;
int second, third;
void search(int level,int i,int j,int k,int l,const Row& w){
 int d=seq[level];
 long long sub=0;
 for(int r=0;r<d;r++)sub+=center[d][r]*a[r];
 int lo=d==1?B[1]:(d==3&&a[1]==0?0:-B[d]-sub/mult[d]);
 int hi=d==1?B[1]:B[d]-sub/mult[d];
 int m=q2*105;
 for(auto e:prod(i,j,k,l)){
  for(int h=lo+md(e.r-lo,m);h<=hi;h+=m){
    if(d==8&&!h)continue;
    if(selected&&((d==2&&h!=second)||(d==3&&h!=third)))continue;
    a[d]=h;
    long long diff=abs(sub+h*mult[d]);
    // Lower bound for |centered coefficient| in units of 1/16.
    int y=diff*16/mult[d];
    if(y>=B[d]*16&&d>1)continue;
    Row z;
    int f=0;
    for(;f<6;f++){
        Wide q=Wide(w[f])-Wide(weights[d][f])*y*y;
        z[f]=q<0 ? -1 : ll(q);
        if(z[f]<0)break;
    }
    if(f<6)continue;
    bscaled[d]=sub+h*mult[d]; if(pruned(d))continue; cnt[level]++;
    if(list_prefixes&&d==3){cout<<a[2]<<" "<<a[3]<<"\n";continue;}
    if(level==7){


        if(!unram(3))continue;
        pass++;
        finish();continue;
    }
    search(level+1,T[i].link[e.u],T[j].link[e.v],T[k].link[e.w],T[l].link[e.y],z);
  }
 }
}
int main(int argc,char**argv){ init();
 assert(argc==5||argc==6||argc==7);
 if(argc==6){assert(string(argv[5])=="--prefixes");list_prefixes=true;}
 if(argc==7){selected=true; second=atoi(argv[5]); third=atoi(argv[6]);}
 assert(atoi(argv[1])==6&&atoi(argv[2])==6&&atoi(argv[3])==7);
 q2=8;
 int i=load("m8"),j=load("m3"),f[10]={},g[10]={};
 f[6]=load("b6");g[7]=load("c7");
 ifstream in("caps.dat");int jobs=0;
 while(in>>d2>>b>>c){
 for(int&x:B){in>>x;assert(in);}
 Row w;
 for(int t=0;t<6;t++){
  for (Row& row:weights){in>>row[t];assert(in);}
  w[t]=256*(10000000000LL-weights[0][t]);
 }
 if(atoi(argv[1])!=d2||atoi(argv[2])!=b||atoi(argv[3])!=c||(atoi(argv[4])!=B[1]))continue;
 load_bounds(d2,b,c);pass=0;centers(B[1]);fill(begin(cnt),end(cnt),0);
 search(0,i,j,f[b],g[c],w);
 cerr<<d2<<" "<<b<<" "<<c<<" "<<B[1]<<"  ";for(int m=0;m<8;m++)cerr<<cnt[m]<<" ";
 cerr<<"pass "<<pass<<" elapsed "<<clock()/double(CLOCKS_PER_SEC)<<endl;jobs++;
 }
 assert(jobs==1);cerr<<"Candidates for exact check: "<<all<<endl;
 cout.flush(); if(!cout)return 1;
}
