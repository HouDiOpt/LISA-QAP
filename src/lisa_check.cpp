// Verify the sorted union of all text parts against the packed lists.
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
typedef unsigned long long u64;
int n,F[64][64];
int priceOf(u64 s){int p=0;for(int i=0;i<n;i++)if(s>>i&1)for(int j=0;j<n;j++)if(!(s>>j&1))p+=F[i][j];return p;}
int main(int argc,char**v){
 ifstream in(v[1]);int R=atoi(v[2]),C=atoi(v[3]);in>>n;vector<int>a(2*n*n);for(int&x:a)in>>x;
 bool first=true;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(a[i*n+j]!=abs(i/C-j/C)+abs(i%C-j%C))first=false;
 int off=first?n*n:0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)F[i][j]=a[off+i*n+j];
 int parts=atoi(v[5]);FILE*pk=fopen(v[6],"rb");if(!pk)return 2;
 set<int> seen;long total=0,bad=0,pad=0;string sizes;
 for(int dim:{R,C})for(int j=1;j<=dim/2;j++){
  int k=j*(n/dim);if(!seen.insert(k).second)continue;
  vector<pair<int,u64>> e;int T=-1;
  for(int h=0;h<parts;h++){
   ifstream f(string(v[4])+"/part"+to_string(h)+"."+to_string(k));int kk,t,b,q;long len;f>>kk>>t>>b>>q>>len;
   if(!f||kk!=k||b!=h||q!=parts||(T!=-1&&T!=t)){printf("header %d %d\n",k,h);return 3;}T=t;
   int p;u64 s;long c=0;while(f>>p>>s){e.push_back({p,s});c++;}
   if(c!=len){printf("length %d %d\n",k,h);return 3;}
  }
  sort(e.begin(),e.end());
  for(size_t i=0;i<e.size();i++){
   if(__builtin_popcountll(e[i].second)!=k||e[i].first>=T||(n<64&&(e[i].second>>n))||(i&&e[i].second==e[i-1].second))bad++;
   if(i%7==0||i<1000){if(priceOf(e[i].second)!=e[i].first)bad++;}
  }
  int hd[3];if(fread(hd,4,3,pk)!=3||hd[0]!=k||hd[1]!=T||hd[2]!=(int)e.size()){printf("packed header mismatch at size %d: %d %d %d vs T %d count %zu\n",k,hd[0],hd[1],hd[2],T,e.size());return 4;}
  vector<unsigned char> buf(16*e.size());if(fread(buf.data(),16,e.size(),pk)!=e.size()){puts("packed short");return 4;}
  for(size_t i=0;i<e.size();i++){
   int p;u64 s;unsigned padv;memcpy(&p,&buf[16*i],4);memcpy(&padv,&buf[16*i+4],4);memcpy(&s,&buf[16*i+8],8);
   if(p!=e[i].first||s!=e[i].second)bad++;if(padv)pad++;
  }
  total+=e.size();sizes+=to_string(k)+":"+to_string(e.size())+" ";
 }
 int extra=fgetc(pk)!=EOF;
 printf("{\"entries\":%ld,\"sizes\":\"%s\",\"mismatch_or_bad\":%ld,\"nonzero_padding\":%ld,\"trailing_bytes\":%d}\n",total,sizes.c_str(),bad,pad,extra);
}
