#if defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using Mask=__uint128_t;
using Ways=__uint128_t;
constexpr int N=100,L=18;
// Decimal on disk for the independent Python checkers. Never truncate a mask.
ostream& operator<<(ostream& out,Mask x){
 char b[40];char *q=b+40;
 do{*--q='0'+int(x%10);x/=10;}while(x);
 return out.write(q,b+40-q);
}
istream& operator>>(istream& in,Mask& x){
 string t;if(!(in>>t))return in;
 x=0;
 for(char c:t){
  if(c<'0'||c>'9'||x>(~Mask(0)-(c-'0'))/10){in.setstate(ios::failbit);break;}
  x=x*10+(c-'0');
 }
 return in;
}
constexpr int D=10, INF=100000000;
int n,R,C,F[N][N],deg[N];
Mask U;
inline Mask bit(int i){return Mask(1)<<i;}
inline int countbits(Mask m){return __builtin_popcountll(m)+__builtin_popcountll(m>>64);}
inline int first(Mask m){return uint64_t(m)?__builtin_ctzll(m):64+__builtin_ctzll(m>>64);}
#define EACH(i,m) for(Mask _##i=(m),i;_##i && ((i=first(_##i)),true);_##i&=_##i-1)
void require(bool b,const string &what){if(!b) throw runtime_error(what);}
void read_dat(const string& path,int rows,int cols){
 R=rows;C=cols;
 ifstream in(path);
 require(bool(in>>n)&&R>=1&&C>=1&&R<=D&&C<=D&&R+C>2&&R+C-2<=L&&n<=N&&n==R*C,"size");
 U=n==8*sizeof(Mask)?~Mask(0):bit(n)-1;
 int a[2][N][N];bool grid[2]={true,true};
 for(int t:{0,1})for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int &x=a[t][i][j];
  require(bool(in>>x)&&x>=0&&x<=1000,"entry");
  if(x!=abs(i/C-j/C)+abs(i%C-j%C))grid[t]=false;
 }
 string extra;require(!(in>>extra)&&(grid[0]||grid[1]),"metric or trailing data");
 int f=grid[0]?1:0;
 for(int i=0;i<n;i++){
  deg[i]=0;
  for(int j=0;j<n;j++){
   F[i][j]=a[f][i][j];
   require(F[i][j]==a[f][j][i]&&(i!=j||!F[i][j]),"flow symmetry or diagonal");
   deg[i]+=F[i][j];
  }
 }
}
int price(Mask s){
 int p=0;
 EACH(i,s){p+=deg[i];EACH(j,s)p-=F[i][j];}
 return p;
}
struct Set{int p;Mask s;bool operator<(const Set&b)const{return tie(p,s)<tie(b.p,b.s);}};

using I=long long;
vector<int> sizes(){
 vector<int> ks;
 for(int m:{R,C})for(int j=1;2*j<=m;j++){
  int k=j*n/m;
  if(find(ks.begin(),ks.end(),k)==ks.end())ks.push_back(k);
 }
 return ks;
}
int added[N][N],shiftCost[N],constantCost;
int priced(Mask s,int k){
 int q=price(s)+shiftCost[k];
 EACH(i,s)q+=added[k][i];
 return q;
}
void readWeights(string path){
 if(path=="-")return;
 ifstream in(path);
 for(int k:sizes()){
  int x;require(bool(in>>x)&&x==k,"price order");
  for(int i=0;i<n;i++){
   int &v=added[k][i];
   require(bool(in>>v)&&v>=-25&&v<=25&&(2*k!=n||v==0),"price range or centre");
   shiftCost[k]=max(shiftCost[k],-k*v);
  }
 }
 string junk;require(!(in>>junk)&&in.eof(),"extra price");
 for(int m:{R,C})for(int j=1;j<m;j++)constantCost+=shiftCost[min(j,m-j)*n/m];
}
I lap(I p[][N],int n,I *rows=nullptr,I *cols=nullptr){
 // Hungarian minimization with costs -p. Check primal and dual equality.
 I u[N+1]={},v[N+1]={};int match[N+1]={},from[N+1]={};
 for(int i=1;i<=n;i++){
  I dist[N+1];fill(dist,dist+n+1,1LL<<58);
  bool used[N+1]={};int j=0;match[0]=i;
  do{
   used[j]=true;int ii=match[j],next=-1;I d=1LL<<58;
   for(int t=1;t<=n;t++)if(!used[t]){
    I c=-p[ii-1][t-1]-u[ii]-v[t];
    if(c<dist[t])dist[t]=c,from[t]=j;
    if(dist[t]<d)d=dist[t],next=t;
   }
   for(int t=0;t<=n;t++)if(used[t])u[match[t]]+=d,v[t]-=d;else dist[t]-=d;
   j=next;
  }while(match[j]);
  do{match[j]=match[from[j]];j=from[j];}while(j);
 }
 I sum=0;
 for(int j=1;j<=n;j++){
  sum+=p[match[j]-1][j-1];
  for(int i=1;i<=n;i++)assert(u[i]+v[j]<=-p[i-1][j-1]);
 }
 assert(sum==v[0]);
 if(rows)for(int i=0;i<n;i++)rows[i]=-u[i+1],cols[i]=-v[i+1];
 return sum;
}

namespace Catalogue {
// Current objective is base + sum d[i] - twice the internal flow.
int id[N],w[N][N],pot[N+1][N],lb[N+1][N+1],d[N];
int limit,part,parts,split;
bool building,sparse,paired;
int tab,cap;
int rowsum[N+1][N],total[N+1],lambda[N+1];
// Certify a bound on the largest eigenvalue of P w P, P = I - J/m.
// Downward diagonal compensation makes every rounded Schur step conservative.
bool certified(int m,int t){
 long long a[N][N];
 for(int i=0;i<m;i++)for(int j=0;j<m;j++)
  a[i][j]=1024LL*(m*m*((i==j?t:0)-w[i][j])+m*(rowsum[m][i]+rowsum[m][j])-total[m]);
 for(int k=0;k<m;k++){
  if(a[k][k]<=0)return false;
  for(int i=k+1;i<m;i++){
   for(int j=k+1;j<=i;j++){
    __int128 v=(__int128)a[i][k]*a[j][k]/a[k][k];
    if(v>1000000000000LL||v< -1000000000000LL)return false;
    a[i][j]-=(long long)v;
   }
   a[i][i]-=m;
  }
 }
 return true;
}
// Find the r-th element by rank. Padding never contributes to the sum.
// For small coefficients choose the narrower initial interval dynamically.
#ifdef __AVX512BW__
inline int smallest(const int *a,int m,int r){
 auto get=[&](int i){
  int len=clamp(m-i,0,16);
  return _mm512_mask_loadu_epi32(_mm512_set1_epi32(32767),(1u<<len)-1,a+i);
 };
 __m512i x=_mm512_packs_epi32(get(0),get(16));
 __m512i y=_mm512_packs_epi32(get(32),get(48));
 int radius=256;
 while(radius<16384){
  auto outside=[&](const __m512i v){
   return _mm512_cmpgt_epi16_mask(_mm512_abs_epi16(v),_mm512_set1_epi16(radius-1))
         & _mm512_cmpneq_epi16_mask(v,_mm512_set1_epi16(32767));
  };
  if(!(outside(x)|outside(y)))break;
  radius*=2;
 }
 int q=-radius;
 for(int step=radius;step;step>>=1){
  __m512i pivot=_mm512_set1_epi16(q+step);
  int rank=__builtin_popcount(_mm512_cmplt_epi16_mask(x,pivot))
          +__builtin_popcount(_mm512_cmplt_epi16_mask(y,pivot));
  if(rank<r)q+=step;
 }
 auto below=[&](__m512i v){
  __m512i pivot=_mm512_set1_epi16(q);
  return _mm512_madd_epi16(_mm512_maskz_sub_epi16(_mm512_cmplt_epi16_mask(v,pivot),v,pivot),
                          _mm512_set1_epi16(1));
 };
 return r*q+_mm512_reduce_add_epi32(_mm512_add_epi32(below(x),below(y)));
}
#endif
bool narrow;
inline int least(int *a,int m,int r){
#ifdef __AVX512BW__
 if(narrow && !building && m<=64)return smallest(a,m,r);
#endif
 nth_element(a,a+r,a+m);
 return accumulate(a,a+r,0);
}
inline bool spectral(int m,int r,int base){
 int a[max(N,64)];
 if(sparse){
  int b=base;
  for(int i=0;i<m;i++)b+=min(0,d[i]-rowsum[m][i]);
  if(b>=limit)return true;
 }
 for(int i=0;i<m;i++)a[i]=m*d[i]-2*r*rowsum[m][i];
 long long s=least(a,m,r)-1LL*lambda[m]*r*(m-r);
 return (s+1LL*m*(base-limit))*m+1LL*r*r*total[m]>-m*m;
}
// Quadratic supporting planes for dense catalogues.
// Diagonal selection is heuristic. Only the subsequent integer certificate
// contributes to a bound. Target inverse diagonal 1/mu by rank-one updates.
namespace Dual {
using I=long long;
constexpr I S=1LL<<26,Q=1LL<<26;
int center;
I t[N],g[N][N],tmp[N];
void fit(int m,int mu){
 // Approximate inverse of diag(t)-W+center*J. No trust in its accuracy.
 for(int i=0;i<m;i++){
  t[i]=(mu+54)*S;
  for(int j=0;j<m;j++)g[i][j]=(i==j?t[i]:0)+S*(center-w[i][j]);
 }
 for(int k=0;k<m;k++){
  I p=g[k][k];if(p<=Q/32)return;
  for(int i=0;i<m;i++){tmp[i]=g[i][k];if(i!=k&&abs(tmp[i])>16*Q)return;}
  for(int i=0;i<m;i++)if(i!=k){
   for(int j=0;j<m;j++)if(j!=k)g[i][j]-=tmp[i]*tmp[j]/p;
   g[i][k]=g[k][i]=tmp[i]*Q/p;
  }
  g[k][k]=-Q*Q/p;
 }
 for(int i=0;i<m;i++)for(int j=0;j<m;j++)g[i][j]=-g[i][j];
 for(int pass=0;pass<24;pass++)for(int k=0;k<m;k++){
  I p=g[k][k];if(p<Q/256||p>8*Q)return;
  I dt=max(-4*S,mu*S-S*Q/p);
  if(abs(t[k]+dt)>200*S)return;
  t[k]+=dt;
  // Sherman-Morrison for a diagonal change dt.
  for(int i=0;i<m;i++){tmp[i]=g[i][k];if(i!=k&&abs(tmp[i])>16*Q)return;}
  for(int i=0;i<m;i++){
   I v=tmp[i]*dt/(Q+p*dt/Q);if(abs(v)>16*Q)return;
   for(int j=0;j<=i;j++){I val=g[i][j]-v*tmp[j]/Q;if(abs(val)>16*Q)return;g[j][i]=g[i][j]=val;}
  }
 }
}
constexpr int P=112,Y=128;
struct Tangent{
 alignas(64) short a[N][P];
#ifdef __AVX512VNNI__
 alignas(64) short pairrow[N/2][2*P];
#endif
 int diag[N];
 bool valid;
 void build(int m){
  // The initial diagonal proposal is advisory. Certify the actual matrix.
  fit(m,3);
  for(int plus:{0,1,2,4,8,16,32,64,128,256,512,1024,2048,4096}){
   I c[N][N];
   for(int i=0;i<m;i++){
    diag[i]=int(t[i]*4/S)+plus;
    for(int j=0;j<m;j++){
     a[i][j]=4*center-4*w[i][j]+(i==j?diag[i]:0);
     c[i][j]=S*a[i][j];
    }
   }
   bool good=true;
   for(int k=0;k<m&&good;k++){
    if(c[k][k]<=0){good=false;break;}
    for(int i=k+1;i<m&&good;i++){
     for(int j=k+1;j<=i;j++){
      __int128 v=(__int128)c[i][k]*c[j][k]/c[k][k];
      if(v>1000000000000LL||v< -1000000000000LL){good=false;break;}
      c[i][j]-=I(v);
     }
     c[i][i]-=m;
    }
   }
   if(good){
#ifdef __AVX512VNNI__
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)pairrow[i/2][2*j+i%2]=a[i][j];
#endif
    valid=true;return;
   }
  }
 }
 int y[P],shift;
 inline bool prune(int m,int r,int base,int iters,const Tangent&prev){
  // Warm start from the parent. Neither the support point nor the slope
  // has to be optimal for the integral separating inequality to hold.
  int g[P]={},v[P]={},lin[P]={},z[P]={};
  int h=prev.shift;
  for(int i=0;i<m;i++){
   y[i]=prev.y[i];lin[i]=Y*(4*d[i]-diag[i]-8*center*r);
  }
  for(int it=0;it<iters;it++){
   int cy[P]={};
#ifdef __AVX512VNNI__
   for(int j=0;j<m;j+=16){
    __m512i acc=_mm512_setzero_si512();
    for(int i=0;i<m;i+=2){
     __m512i ypair=_mm512_set1_epi32(y[i]+(y[i+1]<<16));
     acc=_mm512_dpwssd_epi32(acc,ypair,_mm512_load_si512(pairrow[i/2]+2*j));
    }
    _mm512_storeu_si512(cy+j,acc);
   }
#else
   for(int i=0;i<m;i++){
    int b=y[i];
    for(int j=0;j<P;j++)cy[j]+=a[i][j]*b;
   }
#endif
   I q=(4LL*(base-limit+1)-4*center*r*r)*Y*Y;
   int total=0;
   for(int i=0;i<m;i++){
    g[i]=lin[i]+2*cy[i];q-=I(y[i])*cy[i];
    total+=g[i];v[i]=512*y[i]-g[i];
   }
   if(!it)h=total/m;
   for(int step=0;step<3;step++){
    int sum=0,open=0;
    for(int i=0;i<m;i++){
     int b=v[i]+h;
     sum+=clamp(b,0,512*Y);open+=b>0&&b<512*Y;
    }
    h=clamp(h+clamp((512*Y*r-sum)/max(open,m/4),-65536,65536),-2000000,2000000);
   }
   q+=I(Y)*r*(h+8*center*r*Y);
   int loss=0;
   for(int i=0;i<m;i++){
    loss+=min(0,g[i]-h);
    int b=clamp((v[i]+h+256)>>9,0,Y);
    y[i]=clamp(b+((b-z[i])*(it>0?2:0))/3,0,Y);
    z[i]=b;
   }
   if(q+I(Y)*loss>0)return true;
  }
  shift=h;
  return false;
 }
} tang[N+2];
bool active;
void init(){
 active=n>=40&&!sparse&&*max_element(deg,deg+n)<1000;
 if(!active)return;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(w[i][j]>10)active=false;
 if(!active)return;
 center=(accumulate(deg,deg+n,0)+n*n-1)/(n*n);
 for(int m=14;m<=n;m++)tang[m].build(m);
}
constexpr int iters=4;
void reset(int k){

 for(int i=0;i<n;i++)tang[n+1].y[i]=tang[n].y[i]=Y*k/n;
}
inline bool prune(int m,int r,int base){
 bool b=tang[m].valid&&tang[m].prune(m,r,base,iters,tang[m+1]);return b;
}
}

vector<Set> found;
inline int low(int m,int r){
 int a[N];
 for(int i=0;i<m;i++)a[i]=d[i]-2*(r-1)*pot[m][i];
 return least(a,m,r)+lb[m][r];
}
void dfs(int m,int r,int base,Mask set,int code){
 if(!building && m==split && code%parts!=part)return;
 if(!r||r==m){
  if(!building&&m>split){
   for(int j=m;j>split;j--)code=code*2+int(r!=0);
   if(code%parts!=part)return;
  }
  if(r)for(int i=0;i<m;i++){
   base+=d[i];set|=bit(id[i]);
   for(int j=0;j<i;j++)base-=2*w[i][j];
  }
  if(base<limit){
   if(building)limit=base;
   else {
    found.push_back({base,set});
    if(paired)found.push_back({base,U^set});
    if(cap && (int)found.size()>=2*cap){
     nth_element(found.begin(),found.begin()+cap,found.end());
     limit=found[cap].p;
     found.erase(remove_if(found.begin(),found.end(),[](Set x){return x.p>=limit;}),found.end());
    }
   }
  }
  return;
 }
 if(!building&&Dual::active){
  if(m<=tab&&base+low(m,r)>=limit)return;
  if(m>=14&&Dual::prune(m,r,base))return;
 }else
 if(m<=tab ? base+low(m,r)>=limit : spectral(m,r,base))return;
 int j=m-1,next=(!building&&m>split)?2*code:0;
 dfs(j,r,base,set,next);
 for(int i=0;i<j;i++)d[i]-=2*w[i][j];
 dfs(j,r-1,base+d[j],set|bit(id[j]),next+1);
 for(int i=0;i<j;i++)d[i]+=2*w[i][j];
}
void init(){
 sparse=*max_element(deg,deg+n)<=4;
 Mask rem=U;
 for(int m=n;m>=1;m--){
  long long best=-1;int who=-1;
  EACH(i,rem){
   long long var=0;EACH(j,rem){int x=2*F[i][j]-5;var+=x*x;}
   if(var>best)best=var,who=i;
  }
  if(sparse)who=m-1;
  id[m-1]=who;rem^=bit(who);
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)w[i][j]=F[id[i]][id[j]];
 tab=min(n,sparse?10:n<=16?11:n<=49?32:n<=56?35:37);
 Dual::init();if(Dual::active)tab=30;
 cap=getenv("CAT_CAP")?stoi(getenv("CAT_CAP")):0;
 require(cap>=0&&cap<=5000000,"cap");
 for(int m=tab+1;m<=n;m++){
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)
   total[m]+=w[i][j],rowsum[m][i]+=w[i][j];
  int lo=-1,hi=m*1000;
  while(hi-lo>1){
   int t=(hi+lo)/2;
   if(certified(m,t))hi=t;else lo=t;
  }
  lambda[m]=hi;
 }
 building=true;
 for(int m=1;m<=tab;m++){
  int sum=0,ss[N]={};
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)sum+=w[i][j],ss[i]+=w[i][j];
  if(m>2)for(int i=0;i<m;i++)pot[m][i]=(2*(m-1)*ss[i]-sum+(m-1)*(m-2))/(2*(m-1)*(m-2));
  for(int r=1;r<=m;r++){
   for(int i=0;i<m;i++)d[i]=2*(r-1)*pot[m][i];
   limit=INF;lb[m][r]=-INF;
   dfs(m,r,0,0,0);
   lb[m][r]=limit;
  }
 }
 // In catalogue generation |d| <= degree. Also d >= 2*rowsum-degree.
 // Therefore |m*d-2*r*rowsum| <= m*degree. Check the table terms too.
 narrow=true;
 for(int k:sizes())for(int i=0;i<n;i++)if(deg[i]+abs(added[k][i])>255)narrow=false;
 for(int m=1;m<=tab;m++)for(int i=0;i<m;i++)
  if(255+2*(m-1)*abs(pot[m][i])>16383)narrow=false;
 if(Dual::active) narrow=true; // rank used solely in m<=30 table, |d|<=1015, |pot|<=41
 building=false;
}

// Build and pack in one pass. No unverified text-to-binary shortcut.
void run(string dst,int ac,char**args){
 part=0;parts=1;split=n-min(n,12);init();
 auto ks=sizes();require(ac==2*int(ks.size()),"supply k T in axis order");
 ofstream out(dst,ios::binary);
 for(int k:ks){
  require(stoi(*args++)==k,"size order");
  limit=stoi(*args++);require(limit>=0&&limit<INF,"threshold");
  found.clear();
  for(int i=0;i<n;i++)d[i]=deg[id[i]]+added[k][id[i]];
  paired=2*k==n;
  Dual::reset(k);
  dfs(n-int(paired),k,shiftCost[k],0,0);
  sort(found.begin(),found.end());
  if(cap&&found.size()>size_t(cap)){
   limit=found[cap].p;
   while(!found.empty()&&found.back().p>=limit)found.pop_back();
  }
  require(found.size()<INT_MAX-100&&limit>=0,"length or threshold");
  Mask prev=0;
  for(auto z:found){
   if((z.s&~U)||countbits(z.s)!=k||priced(z.s,k)!=z.p||z.p>=limit||z.s==prev)
    throw runtime_error("catalogue entry");
   prev=z.s;
  }
  int h[]={k,limit,int(found.size())};
  out.write((char*)h,sizeof h);
  out.write((char*)found.data(),found.size()*sizeof(Set));
 }
 out.close();require(bool(out),"pack write");
}
}

// The assignment relaxation. Each fixed line splits rectangles.
// edge[i][b] is the sum of all unshifted prices earned in cell b.
I edge[N][N];
int pay;
constexpr int H=(N+63)/64, O=(D+1)/2;
using Loss=uint16_t;
alignas(64) Loss full[2][D+1][D+1][O][64*H];
alignas(64) unsigned char fast[2][D+1][D+1][O][64*H];
struct State{
 alignas(64) unsigned char residual[64*H];
 Mask possible[2][O];
 int total;
} st[L+1];
bool bytes;
int extra;
int orb(int x,int m){return min(x,m-1-x);}
int orbitCell(int b){return orb(b/C,R)*C+orb(b%C,C);}
// When axis>=0 recompute the assignment dual on both blocks after
// fixing the first ordinary prefix. Only edges in those blocks survive.
void dual(int axis=-1,int mid=0,Mask prefix=0){
 int val[N][N];memset(val,-1,sizeof val);
 int total=constantCost;
 bytes=true;
 for(int part=0;part<=(axis>=0);part++){
  int rows[N],cols[N],m=0,s=0;
  for(int i=0;i<n;i++){
   if(int(bool(prefix&bit(i)))==part)rows[m++]=i;
   if(int((axis?i/C:i%C)<mid)==part)cols[s++]=i;
  }
  require(m==s&&m>0,"block size");
  I p[N][N],u[N],v[N];
  for(int i=0;i<m;i++)for(int b=0;b<m;b++)p[i][b]=edge[rows[i]][cols[b]];
  total+=lap(p,m,u,v);
  for(int i=0;i<m;i++)for(int b=0;b<m;b++){
   I q=u[i]+v[b]-p[i][b];
   require(q>=0&&q<65535,"dual loss range");
   if(q>=255)bytes=false;
   int &z=val[rows[i]][orbitCell(cols[b])];
   require(z==-1||z==q,"unequal reflected losses");
   z=int(q);
  }
 }
 if(axis<0)pay=total;
 extra=pay-total;require(extra>=0,"assignment restriction");
 for(int h:{0,1}){
  int m=h?R:C,other=h?C:R;
  for(int a=0;a<m;a++)for(int t=0;2*t<other;t++){
   for(int i=0;i<n;i++){
    int best=65535;
    for(int b=a+1;b<=m;b++){
     int cell=h?(b-1)*C+t:t*C+b-1;
     int z=val[i][orbitCell(cell)];
     if(z>=0)best=min(best,z);
     full[h][a][b][t][i]=best;
     if(bytes)fast[h][a][b][t][i]=min(255,best);
    }
   }
  }
 }
}
void prep(){
 for(int b=0;b<n;b++)for(int i=0;i<n;i++)
  for(auto [m,t]:{pair(R,b/C),pair(C,b%C)})
   for(int j=1;j<m;j++)if((t<j)!=(2*j>m))edge[i][b]+=added[min(j,m-j)*n/m][i];
 for(int h:{0,1})for(int t=0;2*t<(h?R:C);t++)st[0].possible[h][t]=U;
 dual();
}
vector<Mask> rootMask[N];
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512BW__)
#define TRANSPOSED_BLOCKS
// Lazy incidence index on the same axis only. One 512-bit row per facility.
struct alignas(64) Block {
 uint64_t bits[N][8],marks[8];
 void init(const Mask *a){
  for(int i=0;i<8;i++,a+=64){
   for(int j=0;j<64;j+=8){
    __m512i v=_mm512_loadu_si512(a+j),w=_mm512_loadu_si512(a+j+4);
    __m512i lo=_mm512_permutex2var_epi64(v,_mm512_setr_epi64(0,2,4,6,8,10,12,14),w);
    __m512i hi=_mm512_permutex2var_epi64(v,_mm512_setr_epi64(1,3,5,7,9,11,13,15),w);
    marks[i]|=uint64_t(_mm512_testn_epi64_mask(_mm512_or_si512(lo,hi),_mm512_set1_epi64(-1)))<<j;
    for(int k=0;k<64;k++){
     bits[k][i]|=uint64_t(_mm512_test_epi64_mask(lo,_mm512_set1_epi64(1ULL<<k)))<<j;
    }
    for(int k=64;k<n;k++)bits[k][i]|=uint64_t(_mm512_test_epi64_mask(hi,_mm512_set1_epi64(1ULL<<(k-64))))<<j;
   }
  }
 }
};
vector<unique_ptr<Block>> table[N];
#endif
vector<int> rootPrice[N];
int T[N],minimumP[N];
int shard,shards,cut,solution[N],answer;
using Count=unsigned long long;
Count roots,states;
double seconds;
struct Expired{};
inline void tick(){
 if((++states&65535)==0&&double(clock())/CLOCKS_PER_SEC>seconds)throw Expired();
}
// Packed records contain the already checked, sorted real entries only.
void load(const char *path){
 static_assert(sizeof(Set)==2*sizeof(Mask) && offsetof(Set,s)==sizeof(Mask));
 ifstream packed(path,ios::binary);
 for(int k:sizes()){
  vector<Set> a;
  int header[3];
   require(bool(packed.read((char*)header,sizeof header)) && header[0]==k &&
           header[1]>=0 && header[1]<INF && header[2]>=0 && header[2]<INT_MAX-100,"packed header");
   T[k]=header[1];a.reserve(header[2]+32);a.resize(header[2]);
   require(bool(packed.read((char*)a.data(),a.size()*sizeof(Set))),"packed records");
  minimumP[k]=a.empty()?T[k]:a.front().p;
  // A zero mask marks a lower bound only. It passes every filter.
  vector<int> levels;
  // Sample positions before insertion so repeated prices are harmless.
  for(size_t i=4096;i<a.size();i*=2)levels.push_back(a[i].p);
  size_t h=0;
  rootMask[k].reserve(a.size()+levels.size());rootPrice[k].reserve(a.size()+levels.size());
  for(Set z:a){
   while(h<levels.size()&&levels[h]<=z.p){
    rootMask[k].push_back(0);rootPrice[k].push_back(levels[h++]);
   }
   rootMask[k].push_back(z.s);rootPrice[k].push_back(z.p);
  }
#ifdef TRANSPOSED_BLOCKS
  table[k].resize(rootMask[k].size()/512);
#endif
 }
 require(packed.peek()==EOF && packed.eof(),"extra packed records");
}
struct Pool{
 Mask base,free,groups[D];
 int cnt,need[D];
 Ways ways;
};
Ways choose[N+1][N+1];
struct Generator{
 Ways ways[D];
 int delta[N],bonus[N][D];
 void prepare(const Pool&p,int size){
  Ways product=1;
  for(int u=p.cnt-1;u>=0;--u)
   ways[u]=product*=choose[countbits(p.groups[u])][p.need[u]];
  EACH(i,p.free){
   delta[i]=deg[i]+added[size][i];EACH(j,p.base)delta[i]-=2*F[i][j];
   if(p.ways<1024)continue;
   int sum=0;
   for(int u=p.cnt-1;u>=0;--u){
    int a[N],t=0;
    EACH(j,p.groups[u])if(i!=j)a[t++]=F[i][j];
    int take=p.need[u]-int(bool(p.groups[u]&bit(i)));
    // A future vertex cannot interact with itself. Earlier picks in this
    // group only make this upper bound on future interactions looser.
    require(0<=take && take<=t,"group capacity");
    if(t>take)nth_element(a,a+take,a+t,greater<int>());
    for(int j=0;j<take;j++)sum+=a[j];
    bonus[i][u]=sum;
   }
  }
 }
 bool impossible(const Pool&p,int g,Mask avail,int r,Mask extra,int room){
  for(int u=g;u<p.cnt;u++){
   int a[N],t=0,take=u==g?r:p.need[u];
   EACH(i,(u==g?avail:p.groups[u])){
    int q=delta[i]-bonus[i][g];EACH(j,extra)q-=2*F[i][j];
    a[t++]=q;
   }
   if(t<take)return true;
   if(t>take)nth_element(a,a+take,a+t);
   for(int j=0;j<take;j++)room-=a[j];
  }
  return room<0;
 }
 vector<Set> generated[L];
 // Quotas all one. Split the price among group pairs and take the
 // minimum of each incident pair at each vertex. The residuals are
 // nonnegative by construction.
 int group[D][D],num[D],penalty[N][N],weight[D][N],factor;
 bool singles(const Pool&p,int size){
  if(p.cnt<3||p.ways<1024)return false;
  for(int u=0;u<p.cnt;u++)
   if(p.need[u]!=1||countbits(p.groups[u])>D)return false;
  const int b=p.cnt-1;
  factor=2*b;
  for(int u=0;u<p.cnt;u++){
   num[u]=0;
   EACH(i,p.groups[u]){
    group[u][num[u]++]=i;weight[0][i]=0;
    delta[i]=deg[i]+added[size][i];EACH(j,p.base)delta[i]-=2*F[i][j];
   }
  }
  for(int u=0;u<b;u++)for(int v=u+1;v<=b;v++){
   int row[D],col[D];
   fill(row,row+D,INF);fill(col,col+D,INF);
   for(int a=0;a<num[u];a++)for(int h=0;h<num[v];h++){
    int i=group[u][a],j=group[v][h];
    int e=delta[i]+delta[j]-factor*F[i][j];
    row[a]=min(row[a],e);col[h]=min(col[h],e);
    penalty[i][j]=2*e;
   }
   for(int h=0;h<num[v];h++)weight[0][group[v][h]]+=col[h];
   for(int a=0;a<num[u];a++){
    int i=group[u][a];weight[0][i]+=row[a];
    for(int h=0;h<num[v];h++)penalty[i][group[v][h]]-=row[a]+col[h];
   }
  }
  return true;
 }
 void one(const Pool &p,int depth,int g,Mask s,int value,int lo,int hi){
  tick();
  int bound=value,firstMin=0;
  for(int u=g;u<p.cnt;u++){
   int low=INF;
   for(int h=0;h<num[u];h++)low=min(low,weight[g][group[u][h]]);
   if(u==g)firstMin=low;
   bound+=low;
  }
  if(bound>hi){return;}
  for(int a=0;a<num[g];a++){
   int i=group[g][a];
   int w=weight[g][i];
   if(bound-firstMin+w>hi)continue;
   if(g+1==p.cnt){
    if(value+w>=lo)generated[depth].push_back({(value+w)/factor,s|bit(i)});
    continue;
   }
   for(int u=g+1;u<p.cnt;u++)for(int h=0;h<num[u];h++){
    int j=group[u][h];weight[g+1][j]=weight[g][j]+penalty[i][j];
   }
   one(p,depth,g+1,s|bit(i),value+w,lo,hi);
  }
 }
 // Unlisted completions. Enumerate each group's fixed quota in bit order.
 void gen(const Pool&p,int depth,int g,Mask avail,int r,Mask s,int cost,int lo,int hi){
  tick();
  if(!r){
   if(g+1<p.cnt){gen(p,depth,g+1,p.groups[g+1],p.need[g+1],s,cost,lo,hi);return;}
   if(cost>=lo&&cost<=hi)generated[depth].push_back({cost,s});
   return;
  }
  Mask extra=s^p.base;
  if(p.ways>=1024 && (extra==0 || (r==p.need[g] && ways[g]>=128) || (r>=4 && countbits(avail)>=r+5))
      && impossible(p,g,avail,r,extra,hi-cost)){return;}
  while(countbits(avail)>=r){
   int i=first(avail);avail^=bit(i);
   int q=cost+delta[i];EACH(j,extra)q-=2*F[i][j];
   gen(p,depth,g,avail,r-1,s|bit(i),q,lo,hi);
  }
 }
};
// Simultaneous search, with one domain per oriented line.
struct Both{
 int lines,dim[2],axis[L],k[L],mirror[L],side[L],j[L],mask[2],base[2];
 Mask selected[L];
 struct List{
  vector<Mask> buf;
  vector<int> prices;
  List*prev;
  int ptr,q,floor,len;
  Mask s;
  Mask *data;
#ifdef TRANSPOSED_BLOCKS
  unique_ptr<Block> *blocks;
#endif
  int *cost;
  void grow(){
   size_t cap=min(size_t(INT_MAX-1),max(size_t(32),buf.size()*2));
   buf.resize(cap);
   prices.resize(cap);data=buf.data();cost=prices.data();
  }
  inline unsigned pass8(const Mask *a)const{
#ifdef __AVX512VPOPCNTDQ__
   __m512i v=_mm512_loadu_si512(a),w=_mm512_loadu_si512(a+4);
   __m512i lo=_mm512_permutex2var_epi64(v,_mm512_setr_epi64(0,2,4,6,8,10,12,14),w);
   __m512i hi=_mm512_permutex2var_epi64(v,_mm512_setr_epi64(1,3,5,7,9,11,13,15),w);
   __m512i l=_mm512_and_si512(lo,_mm512_set1_epi64(uint64_t(s)));
   __m512i h=_mm512_and_si512(hi,_mm512_set1_epi64(uint64_t(s>>64)));
   if(!q)return _mm512_testn_epi64_mask(_mm512_or_si512(l,h),_mm512_set1_epi64(-1));
   __m512i counts=_mm512_add_epi64(_mm512_popcnt_epi64(l),_mm512_popcnt_epi64(h));
   return _mm512_cmpeq_epi64_mask(counts,_mm512_set1_epi64(q))|
          _mm512_testn_epi64_mask(_mm512_or_si512(lo,hi),_mm512_set1_epi64(-1));
#else
   unsigned ok=0;
   for(int i=0;i<8;i++)if(!a[i]||countbits(a[i]&s)==q)ok|=1u<<i;
   return ok;
#endif
  }
  bool fill(int idx){
   if(!prev)return false;
   do{
    if(ptr>=prev->len && !prev->fill(ptr))return false;
    int end=prev->len;
    Mask *a=prev->data;
    int *p=prev->cost;
    do{
     if(ptr+8<=end){
#ifdef TRANSPOSED_BLOCKS
      if(blocks && ptr>=4096 && ptr/512<end/512){
       int b=ptr/512;
       auto &slot=blocks[b];
       if(!slot){slot=make_unique<Block>();slot->init(a+512*b);}
       __m512i live=_mm512_set1_epi64(-1);
       EACH(i,s&U){
        __m512i x=_mm512_load_si512(slot->bits[i]);
        live=q?_mm512_and_si512(live,x):_mm512_andnot_si512(x,live);
        if(!_mm512_test_epi64_mask(live,live))break;
       }
       uint64_t pass[8];
       _mm512_storeu_si512(pass,_mm512_or_si512(live,_mm512_load_si512(slot->marks)));
       int start=(ptr%512)/64;
       pass[start]&=~uint64_t(0)<<(ptr%64);
       ptr=(b+1)*512;
       for(int w=start;w<8;w++)for(uint64_t u=pass[w];u;u&=u-1){
        if(len==(int)buf.size())grow();
        int t=b*512+w*64+__builtin_ctzll(u);
        cost[len]=p[t];data[len++]=a[t];
       }
       if(len>idx)return true;
       continue;
      }
#endif
      unsigned ok=pass8(a+ptr);
      ptr+=8;
      if(!ok)continue;
      if(len+8>(int)buf.size())grow();
      while(ok){
       int j=ptr-8+__builtin_ctz(ok);cost[len]=p[j];data[len++]=a[j];ok&=ok-1;
      }
      if(len>idx)return true;
      continue;
     }
     Set z={p[ptr],a[ptr]};++ptr;
     if(z.s && countbits(s&z.s)!=q)continue;
     if(len==(int)buf.size())grow();
     cost[len]=z.p;data[len++]=z.s;
     if(len>idx)return true;
    }while(ptr<end);
   }while(true);
  }
  inline bool get(int idx,Set &z){
   if(idx>=len && !fill(idx))return false;
   z={cost[idx],data[idx]};return true;
  }
 }lists[L][L];
 Generator genaxis;
 int fan,offset;
 Count local;
 bool take(int d){
  // Consecutive second decisions rotate within the root's worker group.
  if(d==0){
   Count a=roots++;
   fan=lines==1?1:min(shards,a<16?shards:a<128?8:a<1024?3:2);
   if(a>=1024)fan=1;
   offset=a%shards;
   local=0;
   return (shard+shards-offset)%shards<fan;
  }
  if(d>1)return true;
  Count b=local++;
  if(int(b%fan)!=(shard+shards-offset)%shards)return false;
  return true;
 }
 void init(){
  lines=0;
  for(int h:{0,1}){
   dim[h]=h?R:C;base[h]=lines;mask[h]=0;
   for(int i=1;i<dim[h];i++){
    int x=lines++;axis[x]=h;side[x]=2*i>dim[h];j[x]=i;
    mirror[x]=base[h]+dim[h]-1-i;
    mask[h]|=bit(x);k[x]=min(i,dim[h]-i)*(n/dim[h]);
    lists[0][x].floor=minimumP[k[x]];
    lists[0][x].prev=nullptr;lists[0][x].data=rootMask[k[x]].data();
    lists[0][x].cost=rootPrice[k[x]].data();lists[0][x].len=rootMask[k[x]].size();
   }

  }
 }
 Mask prefix(int h,int b){
  if(b==0)return 0;
  if(b==dim[h])return U;
  int x=base[h]+b-1;return side[x]?U^selected[x]:selected[x];
 }
 Pool pool(int x,int left){
  int h=axis[x],a=j[x]-1,b=j[x]+1;
  while(a>0&&(left&bit(base[h]+a-1)))--a;
  while(b<dim[h]&&(left&bit(base[h]+b-1)))++b;
  Pool p{};p.ways=1;
  p.base=side[x]?U^prefix(h,b):prefix(h,a);
  p.free=prefix(h,b)^prefix(h,a);
  int q=side[x]?b-j[x]:j[x]-a;
  int last=0;
  for(int i=1;i<=dim[1-h];i++)if(i==dim[1-h]||!(left&bit(base[1-h]+i-1))){
   int g=p.cnt++;
   p.groups[g]=p.free&(prefix(1-h,i)^prefix(1-h,last));
   p.need[g]=q*(i-last);
   p.ways*=choose[countbits(p.groups[g])][p.need[g]];
   last=i;
  }
  return p;
 }
 bool finish(int budget){
  for(int i=0;i<R;i++)for(int l=0;l<C;l++){
   Mask s=(prefix(0,l+1)^prefix(0,l))&(prefix(1,i+1)^prefix(1,i));
   require(countbits(s)==1,"intersection");solution[i*C+l]=first(s);
  }
  answer=0;
  for(int i=0;i<n;i++)for(int l=0;l<n;l++)answer+=F[solution[i]][solution[l]]*(abs(i/C-l/C)+abs(i%C-l%C));
  require(answer<=cut&&answer==2*(cut/2-budget),"raw price");return true;
 }

 inline int restrictLoss(int d,int left,int x){
  int h=axis[x],m=dim[h],mid=j[x],fixed=(mask[h]&~left)>>base[h];
  int lower=fixed&((1<<(mid-1))-1),upper=fixed>>mid;
  int a=lower?32-__builtin_clz(lower):0,b=upper?mid+1+__builtin_ctz(upper):m;
  Mask lo=prefix(h,a),split=prefix(h,mid),hi=prefix(h,b),changed=lo^hi;
  auto &cur=st[d];auto &next=st[d+1];
  int width=(dim[1-h]+1)/2;
  for(int t=0;t<O;t++){
   Mask allowed=0;
   for(int v:{t,m-1-t})if(t*2<m&&v>=a&&v<b)allowed|=v<mid?split^lo:hi^split;
   next.possible[h][t]=(cur.possible[h][t]&~changed)|allowed;
   next.possible[1-h][t]=cur.possible[1-h][t];
  }
  if(!d)dual(h,mid,split);
#if defined(__AVX512BW__)
  if(bytes){
   __m512i sum=_mm512_setzero_si512();
   for(int w=0;w<H;w++){
    __m512i q=_mm512_set1_epi8(-1);
    for(int t=0;t<width;t++){
     auto z=_mm512_mask_blend_epi8(uint64_t(split>>(w*64)),
      _mm512_load_si512(fast[h][mid][b][t]+w*64),_mm512_load_si512(fast[h][a][mid][t]+w*64));
     q=_mm512_mask_min_epu8(q,uint64_t(cur.possible[1-h][t]>>(w*64)),q,z);
    }
    auto r=_mm512_mask_mov_epi8(_mm512_load_si512(cur.residual+w*64),uint64_t(changed>>(w*64)),q);
    _mm512_store_si512(next.residual+w*64,r);
    sum=_mm512_add_epi64(sum,_mm512_sad_epu8(r,_mm512_setzero_si512()));
   }
   next.total=extra+_mm512_reduce_add_epi64(sum);
   return next.total-cur.total;
  }
#elif defined(__AVX2__)
  if(bytes){
   auto expand=[](uint32_t v){
    auto idx=_mm256_setr_epi64x(0,0x0101010101010101LL,0x0202020202020202LL,0x0303030303030303LL);
    auto by=_mm256_shuffle_epi8(_mm256_set1_epi32(v),idx);
    auto bits=_mm256_set1_epi64x(0x8040201008040201ULL);
    return _mm256_cmpeq_epi8(_mm256_and_si256(by,bits),bits);
   };
   auto sum=_mm256_setzero_si256();
   for(int w=0;w<2*H;w++){
    auto load=[w](const unsigned char*p){return _mm256_load_si256((const __m256i*)(p+32*w));};
    auto q=_mm256_set1_epi8(-1),sel=expand(split>>(w*32));
    for(int t=0;t<width;t++){
     auto z=_mm256_blendv_epi8(load(fast[h][mid][b][t]),load(fast[h][a][mid][t]),sel);
     q=_mm256_blendv_epi8(q,_mm256_min_epu8(q,z),expand(cur.possible[1-h][t]>>(w*32)));
    }
    auto r=_mm256_blendv_epi8(load(cur.residual),q,expand(changed>>(w*32)));
    _mm256_store_si256((__m256i*)(next.residual+32*w),r);
    sum=_mm256_add_epi64(sum,_mm256_sad_epu8(r,_mm256_setzero_si256()));
   }
   next.total=extra+_mm256_extract_epi64(sum,0)+_mm256_extract_epi64(sum,1)
                   +_mm256_extract_epi64(sum,2)+_mm256_extract_epi64(sum,3);
   return next.total-cur.total;
  }
#endif
  // Portable wide-loss path, including non-AVX512 targets.
  next.total=extra;
  for(int i=0;i<n;i++){
   int best=65535;
   for(int r=0;2*r<R;r++)if(next.possible[1][r]&bit(i))
    for(int c=0;2*c<C;c++)if(next.possible[0][c]&bit(i))
     best=min(best,int(full[0][c][c+1][r][i]));
   require(best<65535,"empty rectangle");
   next.total+=best;
  }
  return next.total-cur.total;
 }
 bool branch(int d,int left,int budget,int x,Set z,int *off,int *low){
  if(!take(d))return false;
  selected[x]=z.s;
  left^=bit(x);
  budget-=restrictLoss(d,left,x);
  if(!left)return budget>=z.p&&finish(budget-z.p);
  EACH(i,left){
   List &b=lists[d+1][i];
   b.floor=low[i];b.len=0;b.ptr=off[i];b.prev=&lists[d][i];
   // A subset must have zero intersection with the complement.
   int mode=axis[i]!=axis[x]?3:side[i]!=side[x]?2:k[i]<k[x]?0:1;
#ifdef TRANSPOSED_BLOCKS
   b.blocks=(!d&&mode!=3)?table[k[i]].data():nullptr;
#endif
   b.q=mode==3?k[i]*k[x]/n:mode==1?k[x]:0;b.s=mode==0?~z.s:z.s;
  }
  return go(d+1,left,budget-z.p);
 }
 bool go(int d,int left,int budget){
  tick();
  int off[L]={},low[L],sum=0,eligible=left,mult[L];
  bool fresh[2]={(mask[0]&left)==mask[0],(mask[1]&left)==mask[1]};
  bool transpose=!d&&R==C;
  Set z[L]={};bool listed[L]={};
  EACH(i,left){
   if((fresh[axis[i]]&&side[i])||(transpose&&axis[i])){eligible^=bit(i);continue;}
   mult[i]=(fresh[axis[i]]&&i!=Mask(mirror[i])?2:1)*(transpose?2:1);
   low[i]=lists[d][i].floor;sum+=mult[i]*low[i];
  }
  if(sum>budget)return false;
  EACH(i,eligible){
   listed[i]=lists[d][i].get(0,z[i]);
   int p=listed[i]?z[i].p:T[k[i]];
   sum+=mult[i]*(p-low[i]);low[i]=p;
   if(sum>budget)return false;
  }
  EACH(i,eligible){
   if(fresh[axis[i]])low[mirror[i]]=low[i];
   if(transpose)low[i+base[1]]=low[mirror[i]+base[1]]=low[i];
  }
  for(;;){
   tick();int x=-1;long long best=LLONG_MAX;
   EACH(i,eligible)if(listed[i]){
    // Prefer the least advanced list, then the smaller cut side.
    long long score=z[i].s?64LL*off[i]+k[i]:64LL*off[i];
    if(!z[i].s)score-=128;
    if(score<best)x=i,best=score;
   }
   if(x<0)break;
   if(z[x].s){
    if(branch(d,left,budget,x,z[x],off,low))return true;
   }
   listed[x]=lists[d][x].get(++off[x],z[x]);
   if(fresh[axis[x]])off[mirror[x]]=off[x];
   if(transpose)off[x+base[1]]=off[mirror[x]+base[1]]=off[x];
   int p=listed[x]?z[x].p:T[k[x]];
   sum+=mult[x]*(p-low[x]);low[x]=p;
   if(fresh[axis[x]])low[mirror[x]]=p;
   if(transpose)low[x+base[1]]=low[mirror[x]+base[1]]=p;
   if(sum>budget)return false;
  }

  int x=-1;Pool q{};
  EACH(i,eligible){
   Pool p=pool(i,left);
   if(x<0||p.ways<q.ways)x=i,q=p;
  }
  auto &g=genaxis;auto &a=g.generated[d];
  a.clear();
  if(g.singles(q,k[x])){
   g.one(q,d,0,q.base,g.factor*priced(q.base,k[x]),g.factor*T[k[x]],g.factor*(budget-sum+T[k[x]]));
  }else
  {g.prepare(q,k[x]);g.gen(q,d,0,q.groups[0],q.need[0],q.base,priced(q.base,k[x]),T[k[x]],budget-sum+T[k[x]]);}
  sort(a.begin(),a.end());
  for(Set y:a)if(branch(d,left,budget,x,y,off,low))return true;
  return false;
 }
}both;

bool solve(){
 for(int i=0;i<=n;i++){choose[i][0]=1;for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];}
 if(cut<0)return false;
 both.init();
 return both.go(0,(1<<both.lines)-1,cut/2+pay);
}
void worker(int argc,char**v){
 require(argc==11,"search dat R C weights records cutoff shard shards seconds");
 cut=stoi(v[7]);shard=stoi(v[8]);shards=stoi(v[9]);seconds=stod(v[10]);
 require(seconds>0&&isfinite(seconds),"seconds");
 prep();load(v[6]);
 require(shard>=0&&shard<shards&&shards<=100000000&&cut<INF,"argument");
 int root=-pay;
 for(int m:{R,C})for(int j=1;j<m;j++)root+=minimumP[min(j,m-j)*n/m];
 string verdict;
 try{verdict=solve()?"WITNESS":"EXHAUSTED";}catch(Expired&){verdict="TIMEOUT";}
 cout<<"{\"verdict\":\""<<verdict<<"\",\"cutoff\":"<<cut<<",\"shard\":"<<shard<<",\"shards\":"<<shards
 <<",\"pay\":"<<pay<<",\"root\":"<<root<<",\"roots\":"<<roots;
 if(verdict=="WITNESS"){
  cout<<",\"price\":"<<answer<<",\"layout\":[";
  for(int i=0;i<n;i++)cout<<(i?",":"")<<solution[i];
  cout<<"]";
 }
 cout<<"}\n";
}
int main(int argc,char**v){
 require(argc>=7,"MODE dat R C prices ...");
 string mode=v[1];
 read_dat(v[2],stoi(v[3]),stoi(v[4]));
 require(n>64,"wide grid required");
 readWeights(v[5]);
 if(mode=="build")Catalogue::run(v[6],argc-7,v+7);
 else if(mode=="search")worker(argc,v);
 else throw runtime_error("unknown mode");
}
