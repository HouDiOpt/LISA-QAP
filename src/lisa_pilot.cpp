#if defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
#include "reader.hpp"
#include <omp.h>
// Parallel rank selection. Final lists use lisa_lists.
// Current objective is base + sum d[i] - twice the internal flow.
int id[N],w[N][N],pot[N+1][N],lb[N+1][N+1];
thread_local int d[N];
int limit,parts,split;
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
inline int low(int m,int r){
 int a[N];
 for(int i=0;i<m;i++)a[i]=d[i]-2*(r-1)*pot[m][i];
 return least(a,m,r)+lb[m][r];
}
// Serial table construction only, before any parallel work.
void table_dfs(int m,int r,int base){
 if(!r||r==m){
  if(r)for(int i=0;i<m;i++){
   base+=d[i];
   for(int j=0;j<i;j++)base-=2*w[i][j];
  }
  limit=min(limit,base);
  return;
 }
 if(base+low(m,r)>=limit)return;
 int j=m-1;
 table_dfs(j,r,base);
 for(int i=0;i<j;i++)d[i]-=2*w[i][j];
 table_dfs(j,r-1,base+d[j]);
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
   table_dfs(m,r,0);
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

// Suspend at a fixed node budget, never at a clock deadline. A pending
// subtree needs only its free prefix, remaining cardinality and fixed set.
// Its base is price(set), and d is restored from the selected vertices.
struct Root { int m,r; Mask set; };
constexpr int budget=65536;
struct alignas(64) Lane {
 int part,left;
 deque<Root> pending;
 vector<Set> hits;
 void visit(int m,int r,int base,Mask set){
  if(!left){pending.push_back({m,r,set});return;}
  --left;
  if(!r||r==m){
   if(r)for(int i=0;i<m;i++){
    base+=d[i];set|=bit(id[i]);
    for(int j=0;j<i;j++)base-=2*w[i][j];
   }
   if(base<limit){
    hits.push_back({base,set});
    if(paired)hits.push_back({base,U^set});
   }
   return;
  }
  if(m<=tab ? base+low(m,r)>=limit : spectral(m,r,base))return;
  int j=m-1;
  visit(j,r,base,set);
  for(int i=0;i<j;i++)d[i]-=2*w[i][j];
  visit(j,r-1,base+d[j],set|bit(id[j]));
  for(int i=0;i<j;i++)d[i]+=2*w[i][j];
 }
 void advance(){
  hits.clear();
  left=budget;
  while(left&&!pending.empty()){
   auto [m,r,set]=pending.back();
   pending.pop_back();
   for(int i=0;i<m;i++){
    d[i]=deg[id[i]];
    EACH(j,set)d[i]-=2*F[id[i]][j];
   }
   size_t old=pending.size();
   visit(m,r,price(set),set);
   // The recursive unwind emitted the next subtrees in DFS order.
   reverse(pending.begin()+old,pending.end());
  }
 }
};

// Apply the original 2B -> price[B] trim to the merged pilot stream.
// The common exclusive ceiling is valid for every unfinished subtree:
// a trim witnesses B+1 distinct sets at or below that price. No rank
// q<=B can exceed it. A boundary tie is recovered by the fresh final build.
struct Row { int p,part; Mask s; };
void pilot(int k,const string& dir){
 paired=2*k==n;
 limit=INF-1;
 vector<Lane> lanes(parts);
 for(int i=0;i<parts;i++){
  lanes[i].part=i;
  lanes[i].hits.reserve(2*budget);
 }
 // Complete forced early leaves to their unique 12-bit prefix. At half
 // size the missing high bit is zero, just as in the enumerator.
 int codes=1<<(n-split-int(paired));
 for(int code=codes-1;code>=0;--code){
  int r=k-__builtin_popcount(unsigned(code));
  if(r<0||r>split)continue;
  Mask set=0;
  EACH(j,code)set|=bit(id[split+j]);
  lanes[code%parts].pending.push_back({split,r,set});
 }
 vector<Row> kept;
 kept.reserve(2*cap);
 vector<int> order(parts);
 for(;;){
  // Reassign disjoint subtrees only between waves. The original part
  // follows the work, including both halves of a complementary pair.
  for(auto &dst:lanes)if(dst.pending.empty()){
   auto src=max_element(lanes.begin(),lanes.end(),[](const Lane& a,const Lane& b){
    return a.pending.size()<b.pending.size();
   });
   if(src->pending.empty())break;
   size_t take=src->pending.size()/2;
   if(!take)continue;
   dst.part=src->part;
   while(take--){dst.pending.push_back(src->pending.front());src->pending.pop_front();}
  }
  if(all_of(lanes.begin(),lanes.end(),[](const Lane& a){return a.pending.empty();}))break;
  // All lanes read the same immutable limit. Only the main thread trims.
  #pragma omp parallel for schedule(static)
  for(int i=0;i<parts;i++)lanes[i].advance();
  iota(order.begin(),order.end(),0);
  stable_sort(order.begin(),order.end(),[&](int a,int b){return lanes[a].part<lanes[b].part;});
  for(int i:order){
   const auto &lane=lanes[i];
   for(auto x:lane.hits)if(x.p<limit){
    kept.push_back({x.p,lane.part,x.s});
    if(int(kept.size())==2*cap){
     nth_element(kept.begin(),kept.begin()+cap,kept.end(),
                 [](Row a,Row b){return tie(a.p,a.s)<tie(b.p,b.s);});
     limit=kept[cap].p;
     kept.erase(remove_if(kept.begin(),kept.end(),[](Row x){return x.p>=limit;}),kept.end());
    }
   }
  }
 }
 vector<vector<Set>> files(parts);
 vector<size_t> sizes(parts);
 for(auto x:kept)++sizes[x.part];
 for(int i=0;i<parts;i++)files[i].reserve(sizes[i]);
 for(auto x:kept)files[x.part].push_back({x.p,x.s});
 #pragma omp parallel for schedule(static)
 for(int i=0;i<parts;i++){
  auto &found=files[i];
  sort(found.begin(),found.end());
  ofstream out(dir+"/part"+to_string(i)+"."+to_string(k));
  out<<k<<" "<<limit<<" "<<i<<" "<<parts<<" "<<found.size()<<"\n";
  for(auto [p,s]:found){require(price(s)==p&&countbits(s)==k,"catalogue price");out<<p<<" "<<s<<"\n";}
  out.close();require(bool(out),"catalogue write");
 }
}
int main(int argc,char**v){
 require(argc>=9&&argc%2==1,"lisa_pilot dat R C workers parts directory k T ...");
 read_dat(v[1],stoi(v[2]),stoi(v[3]));
 int workers=stoi(v[4]);parts=stoi(v[5]);split=n-min(n,12);
 require(workers>=1&&workers<=parts&&parts<=24,"partition");
 require(argc<=7+2*(n/2),"number of sizes");
 omp_set_dynamic(0);
 omp_set_num_threads(workers);
 int actual=0;
 #pragma omp parallel
 {
  #pragma omp single
  actual=omp_get_num_threads();
 }
 require(actual==workers,"pilot worker count");
 init();
 require(cap>0&&1LL*((argc-7)/2)*parts*2*cap*32<=18000000000LL,"pilot cap");
 for(int t=7;t<argc;t+=2){
  int k=stoi(v[t]);
  require(k>0&&k<=n/2&&stoi(v[t+1])==INF-1,"k or threshold");
  pilot(k,v[6]);
 }
}
