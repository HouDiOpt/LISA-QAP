#if defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
#include "reader.hpp"
vector<Mask> rootMask[N];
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
void load(string dir,int parts,const char *readPath,const char *writePath){
 static_assert(sizeof(Set)==16 && offsetof(Set,s)==8);
 ifstream packed;
 ofstream save;
 if(readPath)packed.open(readPath,ios::binary);
 if(writePath)save.open(writePath,ios::binary);
 for(int dim:{R,C})for(int j=1;j<=dim/2;j++){
  int k=j*(n/dim);if(minimumP[k]!=-1)continue;
  vector<Set> a;
  if(readPath){
   int header[3];
   require(bool(packed.read((char*)header,sizeof header)) && header[0]==k &&
           header[1]>=0 && header[1]<INF && header[2]>=0 && header[2]<INT_MAX-100,"packed header");
   T[k]=header[1];a.reserve(header[2]+32);a.resize(header[2]);
   require(bool(packed.read((char*)a.data(),a.size()*sizeof(Set))),"packed records");
  }else{
   for(int h=0;h<parts;h++){
    ifstream f(dir+"/part"+to_string(h)+"."+to_string(k));
    int x,t,b,q,len;
    require(bool(f>>x>>t>>b>>q>>len)&&x==k&&b==h&&q==parts&&t>=0&&t<INF&&(!h||T[k]==t)&&len>=0,"header");
    T[k]=t;
    while(len--){
     Set z{}; require(bool(f>>z.p>>z.s)&&!(z.s&~U)&&countbits(z.s)==k&&price(z.s)==z.p&&z.p<t,"entry");
     a.push_back(z);
    }
    string end;require(!(f>>end),"extra");
   }
   sort(a.begin(),a.end());
   for(size_t i=1;i<a.size();i++)require(a[i].s!=a[i-1].s,"duplicate");
   require(a.size()<INT_MAX-100,"list size");
   if(writePath){
    int header[]={k,T[k],int(a.size())};
    save.write((char*)header,sizeof header);
    save.write((char*)a.data(),a.size()*sizeof(Set));
   }
  }
  minimumP[k]=a.empty()?T[k]:a.front().p;
  // A zero mask marks a lower bound only. It passes every filter.
  if(!writePath && (n>=49 || n==40)){
   vector<int> levels;
   if(n==64){
    // Sample positions before insertion so repeated prices are harmless.
    for(size_t i=4096;i<a.size();i*=2)levels.push_back(a[i].p);
   }else{
    for(int delta:{42,52,60,68,76,84})
     levels.push_back(minimumP[k]+delta*(n==40?20:1));
   }
   for(int price:levels){
    Set mark={price,0};
    if(mark.p<T[k])a.insert(lower_bound(a.begin(),a.end(),mark),mark);
   }
  }
  if(!writePath){
   rootMask[k].reserve(a.size());rootPrice[k].reserve(a.size());
   for(Set z:a){rootMask[k].push_back(z.s);rootPrice[k].push_back(z.p);}
  }
 }
 if(writePath){save.close();require(bool(save),"packed write");}
 if(readPath)require(packed.peek()==EOF && packed.eof(),"extra packed records");
}
struct Pool{
 Mask base,free,groups[D];
 int cnt,need[D];
 long long ways;
};
long long choose[N+1][N+1];
struct Generator{
 long long ways[D];
 int delta[N],bonus[N][D];
 void prepare(const Pool&p){
  long long product=1;
  for(int u=p.cnt-1;u>=0;--u)
   ways[u]=product*=choose[countbits(p.groups[u])][p.need[u]];
  EACH(i,p.free){
   delta[i]=deg[i];EACH(j,p.base)delta[i]-=2*F[i][j];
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
  int *cost;
  void grow(){
   size_t cap=max(size_t(32),buf.size()*2);
   buf.resize(cap);
   prices.resize(cap);data=buf.data();cost=prices.data();
  }
#if defined(__AVX2__) && !defined(__AVX512VPOPCNTDQ__)
  // One result bit per 64-bit mask. PSHUFB looks up both nibbles
  // independently in the two 128-bit halves. SAD sums eight bytes.
  inline unsigned pass4(const Mask *a)const{
   __m256i v=_mm256_loadu_si256((const __m256i*)a);
   __m256i x=_mm256_and_si256(v,_mm256_set1_epi64x(s));
   __m256i zero=_mm256_setzero_si256();
   __m256i ok;
   if(!q)ok=_mm256_cmpeq_epi64(x,zero);
   else{
    const __m256i nib=_mm256_set1_epi8(15);
    const __m256i lut=_mm256_broadcastsi128_si256(
     _mm_setr_epi8(0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4));
    __m256i lo=_mm256_shuffle_epi8(lut,_mm256_and_si256(x,nib));
    __m256i hi=_mm256_shuffle_epi8(lut,_mm256_and_si256(_mm256_srli_epi16(x,4),nib));
    __m256i counts=_mm256_sad_epu8(_mm256_add_epi8(lo,hi),zero);
    ok=_mm256_or_si256(_mm256_cmpeq_epi64(counts,_mm256_set1_epi64x(q)),
                       _mm256_cmpeq_epi64(v,zero));
   }
   return _mm256_movemask_pd(_mm256_castsi256_pd(ok));
  }
#endif
  bool fill(int idx){
   if(!prev)return false;
   do{
    if(ptr>=prev->len && !prev->fill(ptr))return false;
    int end=prev->len;
    Mask *a=prev->data;
    int *p=prev->cost;
    do{
#if defined(__AVX512VPOPCNTDQ__)
     if(ptr+8<=end){
      __m512i v=_mm512_loadu_si512(a+ptr);
      __m512i w=_mm512_popcnt_epi64(_mm512_and_si512(v,_mm512_set1_epi64(s)));
      unsigned ok=_mm512_cmpeq_epi64_mask(w,_mm512_set1_epi64(q))|_mm512_testn_epi64_mask(v,v);
      ptr+=8;
      if(!ok)continue;
      if(len+8>(int)buf.size())grow();
      _mm512_mask_compressstoreu_epi64(data+len,ok,v);
#ifdef __AVX512VL__
      _mm256_mask_compressstoreu_epi32(cost+len,ok,_mm256_loadu_si256((const __m256i*)(p+ptr-8)));
#else
      __m512i values=_mm512_maskz_loadu_epi32(255,p+ptr-8);
      _mm512_mask_compressstoreu_epi32(cost+len,ok,values);
#endif
      len+=countbits(ok);
      if(len>idx)return true;
      continue;
     }
#elif defined(__AVX2__)
     if(ptr+8<=end){
      unsigned ok=pass4(a+ptr)|(pass4(a+ptr+4)<<4);
      ptr+=8;
      if(!ok)continue;
      if(len+8>(int)buf.size())grow();
      while(ok){
       int j=ptr-8+first(ok);cost[len]=p[j];data[len++]=a[j];ok&=ok-1;
      }
      if(len>idx)return true;
      continue;
     }
#endif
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
 bool branch(int d,int left,int budget,int x,Set z,int *off,int *low){
  if(!take(d))return false;
  selected[x]=z.s;
  left^=bit(x);
  if(!left)return finish(budget-z.p);
  EACH(i,left){
   List &b=lists[d+1][i];
   b.floor=low[i];b.len=0;b.ptr=off[i];b.prev=&lists[d][i];
   // A subset must have zero intersection with the complement.
   int mode=axis[i]!=axis[x]?3:side[i]!=side[x]?2:k[i]<k[x]?0:1;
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
    long long score=z[i].s?64LL*off[i]+k[i]:(n==64?64LL*off[i]:-1);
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
  g.prepare(q);
  a.clear();g.gen(q,d,0,q.groups[0],q.need[0],q.base,price(q.base),T[k[x]],budget-sum+T[k[x]]);
  sort(a.begin(),a.end());
  for(Set y:a)if(branch(d,left,budget,x,y,off,low))return true;
  return false;
 }
}both;

bool solve(){
 for(int i=0;i<=n;i++){choose[i][0]=1;for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];}
 if(cut<0)return false;
 both.init();
 return both.go(0,(1<<both.lines)-1,cut/2);
}
int main(int argc,char**v){
 bool pack=argc==8 && string(v[6])=="--pack";
 require(pack||argc==10||argc==11,"search dat R C dir parts cutoff shard shards seconds");
 read_dat(v[1],stoi(v[2]),stoi(v[3]));
 fill(minimumP,minimumP+N,-1);load(v[4],stoi(v[5]),argc==11?v[10]:nullptr,pack?v[7]:nullptr);
 if(pack)return 0;
 cut=stoi(v[6]);shard=stoi(v[7]);shards=stoi(v[8]);seconds=stod(v[9]);
 require(shard>=0&&shard<shards&&shards<=100000000&&cut<INF,"argument");
 string verdict;
 try{verdict=solve()?"WITNESS":"EXHAUSTED";}catch(Expired&){verdict="TIMEOUT";}
 cout<<"{\"verdict\":\""<<verdict<<"\",\"cutoff\":"<<cut<<",\"shard\":"<<shard<<",\"shards\":"<<shards
 <<",\"roots\":"<<roots;
 if(verdict=="WITNESS"){
  cout<<",\"price\":"<<answer<<",\"layout\":[";
  for(int i=0;i<n;i++)cout<<(i?",":"")<<solution[i];
  cout<<"]";
 }
 cout<<"}\n";
}
