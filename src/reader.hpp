#pragma once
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
using Mask=uint64_t;
constexpr int N=64, L=14, INF=100000000;
#ifdef EXTENDED
constexpr int D=11, MAX_FLOW=3345;
#else
constexpr int D=10, MAX_FLOW=1000;
#endif
int n,R,C,F[N][N],deg[N];
Mask U;
inline Mask bit(int i){return Mask(1)<<i;}
inline int countbits(Mask m){return __builtin_popcountll(m);}
inline int first(Mask m){return __builtin_ctzll(m);}
#define EACH(i,m) for(Mask _##i=(m),i;_##i && ((i=first(_##i)),true);_##i&=_##i-1)
void require(bool b,const string &what){if(!b) throw runtime_error(what);}
void read_dat(const string& path,int rows,int cols){
 R=rows;C=cols;
 ifstream in(path);
 require(bool(in>>n)&&R>=1&&C>=1&&R<=D&&C<=D&&R+C>2&&R+C-2<=L&&n<=N&&n==R*C,"size");
 U=n==64?~Mask(0):bit(n)-1;
 int a[2][N][N];bool grid[2]={true,true};
 for(int t:{0,1})for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int &x=a[t][i][j];
  require(bool(in>>x)&&x>=0&&x<=MAX_FLOW,"entry");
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
