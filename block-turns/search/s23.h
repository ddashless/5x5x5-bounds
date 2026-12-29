// Stages 2 and 3 of the 5x5x5. Built with WQ=1 so the turn list also has U and D wide quarter turns.
#pragma once
#define WQ 1
#include "c5.h"
#include <immintrin.h>
static Cube Q;
struct S3{ // 24 wing slots renumbered: bits 0-11 low slots by edge, 12-23 the matching high slots
  int slot[24],num[24],part[24];u32 low=0xfff,NY;vector<int> mv;/*turns of stage 3*/vector<array<u8,24>> wp,mp;/*all 28 turns: wings, middle-edge frames in new numbering*/vector<array<u16,2048>> cm;vector<vector<u32>> ym;
  u32 off[4096];u16 rk12[4096];vector<u32> un;
  u32 rk(u32 y)const{return off[y>>12]+rk12[y&4095];}
  static u32 mapmask(u32 y,const array<u8,24>&p){u32 r=0;while(y){r|=1u<<p[__builtin_ctz(y)];y&=y-1;}return r;}
  // orientation c: bit e set if the middle edge in slot e shows its low side at the high slot. 11 free bits, the 12th makes the count even
  static int full(int c){return c|(__builtin_popcount(c)&1)<<11;}
  static int cmove(int c,const array<u8,24>&p){int f=full(c),r=0;for(int e=0;e<12;e++){int q=p[e+12*(f>>e&1)];if(q>=12)r|=1<<(q-12);}return r&2047;}
  S3(){for(int i=0;i<24;i++){V v=Q.wing[i];for(int&c:v)if(abs(c)==1)c=-c;part[i]=Q.wi.at(v);}int col[24];fill(col,col+24,-1);int nc=0;for(int s=0;s<24;s++)if(col[s]<0){vector<int> st{s};col[s]=nc;while(st.size()){int x=st.back();st.pop_back();for(auto&m:Q.mv)if(m.pw==2||(!m.wide&&m.ax!=2))for(int y:{(int)m.W[x],(int)m.M[x]})if(col[y]<0)col[y]=nc,st.push_back(y);}nc++;}
    if(nc!=2)abort();int n=0;for(int i=0;i<24;i++)if(!col[i])slot[n]=i,slot[n+12]=part[i],n++;if(n!=12)abort();for(int i=0;i<24;i++)num[slot[i]]=i;
    for(size_t j=0;j<Q.mv.size();j++){auto&m=Q.mv[j];array<u8,24> a,b;for(int i=0;i<24;i++)a[i]=num[m.W[slot[i]]],b[i]=num[m.M[slot[i]]];for(int e=0;e<12;e++)if((b[e]+12)%24!=b[e+12])abort();wp.push_back(a);mp.push_back(b);if(!m.wide||m.pw==2)mv.push_back(j);}
    int k[13]={0};for(int x=0;x<4096;x++)rk12[x]=k[__builtin_popcount(x)]++;u32 o=0;for(int x=0;x<4096;x++){off[x]=o;o+=k[12-__builtin_popcount(x)];}NY=o;if(NY!=2704156)abort();
    un.resize(NY);for(u32 h=0;h<4096;h++)for(u32 l=0;l<4096;l++)if(__builtin_popcount(h)+__builtin_popcount(l)==12)un[off[h]+rk12[l]]=h<<12|l;
    for(int j:mv){array<u16,2048> c;for(int i=0;i<2048;i++)c[i]=cmove(i,mp[j]);cm.push_back(c);vector<u32> y(NY);for(u32 i=0;i<NY;i++)y[i]=rk(mapmask(un[i],wp[j]));ym.push_back(y);}
  }};
