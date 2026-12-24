#if defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
#include "reader.hpp"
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
 if(narrow && !building)return smallest(a,m,r);
#endif
 nth_element(a,a+r,a+m);
 return accumulate(a,a+r,0);
}
inline bool spectral(int m,int r,int base){
 int a[N];
 if(sparse){
  int b=base;
  for(int i=0;i<m;i++)b+=min(0,d[i]-rowsum[m][i]);
  if(b>=limit)return true;
 }
 for(int i=0;i<m;i++)a[i]=m*d[i]-2*r*rowsum[m][i];
 long long s=least(a,m,r)-1LL*lambda[m]*r*(m-r);
 return (s+1LL*m*(base-limit))*m+1LL*r*r*total[m]>-m*m;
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
 cap=getenv("CAT_CAP")?stoi(getenv("CAT_CAP")):0;
 require(cap>=0&&cap<=5000000,"cap");
 for(int m=tab+1;m<=n;m++){
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)
   total[m]+=w[i][j],rowsum[m][i]+=w[i][j];
  int lo=-1,hi=m*1000;
#ifdef EXTENDED
  hi=max(hi,*max_element(rowsum[m],rowsum[m]+m));
#endif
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
 narrow=*max_element(deg,deg+n)<=255;
 for(int m=1;m<=tab;m++)for(int i=0;i<m;i++)
  if(255+2*(m-1)*abs(pot[m][i])>16383)narrow=false;
 building=false;
}
int main(int argc,char**v){
 require(argc>=9&&argc%2==1,"lisa_lists dat R C part parts prefix k T ...");
 read_dat(v[1],stoi(v[2]),stoi(v[3]));
 part=stoi(v[4]);parts=stoi(v[5]);split=n-min(n,12);
 require(part>=0&&part<parts&&parts<=4096,"partition");
 init();
 for(int t=7;t<argc;t+=2){
  int k=stoi(v[t]);limit=stoi(v[t+1]);found.clear();
  require(k>0&&k<=n/2&&limit>=0&&limit<INF,"k or threshold");
  for(int i=0;i<n;i++)d[i]=deg[id[i]];
  // For a half-size cut the first excluded vertex selects one of each
  // complementary pair. The leading zero leaves the partition code unchanged.
  paired=2*k==n;
  dfs(n-int(paired),k,0,0,0);
  sort(found.begin(),found.end());
  ofstream out(string(v[6])+"."+to_string(k));
  out<<k<<" "<<limit<<" "<<part<<" "<<parts<<" "<<found.size()<<"\n";
  for(auto [p,s]:found){require(price(s)==p&&countbits(s)==k,"catalogue price");out<<p<<" "<<s<<"\n";}
  out.close();require(bool(out),"catalogue write");
 }
}
