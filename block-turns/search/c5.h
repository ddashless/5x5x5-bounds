// 5x5x5 with outer turns and wide half turns. Wings, midge frames and centres as permutations.
#pragma once
#include <bits/stdc++.h>
#include <thread>
#include <atomic>
using namespace std;typedef uint8_t u8;typedef uint16_t u16;typedef uint32_t u32;typedef uint64_t u64;
typedef array<int,3> V;
#ifndef WQ
#define WQ 0 // 1: also the wide quarter turns of the U and D sides
#endif
struct Mv{int ax,side,pw;bool wide;u8 W[24],M[24],C[48];};
struct Cube{ // coordinates -2..2 for cubies; a wing slot is a cubie (two coords +-2, third +-1); centres carry the face normal (+-3)
  vector<V> wing,cen;map<V,int> wi,ci;vector<Mv> mv;int axisOf[48];
  static V rot(V v,int ax,int q){for(;q;q--){int a=(ax+1)%3,b=(ax+2)%3;int t=v[a];v[a]=-v[b];v[b]=t;}return v;}
  Cube(){for(int x=-2;x<3;x++)for(int y=-2;y<3;y++)for(int z=-2;z<3;z++){V v{x,y,z};int n2=0,n1=0;for(int c:v)n2+=abs(c)==2,n1+=abs(c)==1;if(n2==2&&n1==1){wi[v]=wing.size();wing.push_back(v);}}
    // centres: axis blocks of 16, first 8 t-centres then 8 x-centres; inside, + face first
    for(int ax=0;ax<3;ax++)for(int k=0;k<2;k++)for(int s=1;s>-2;s-=2)for(int i=0;i<4;i++){V v;v[ax]=3*s;int a=(ax+1)%3,b=(ax+2)%3;V u=v;u[a]=k?1:1;u[b]=k?1:0;u=rot(u,ax,i);axisOf[cen.size()]=ax;ci[u]=cen.size();cen.push_back(u);}
    assert(wing.size()==24&&cen.size()==48&&ci.size()==48);
    for(int ax=0;ax<3;ax++)for(int s=1;s>-2;s-=2)for(int w=0;w<2;w++)for(int p=1;p<4;p++){if(w&&p!=2&&!(WQ&&ax==1))continue;Mv m;m.ax=ax;m.side=s;m.pw=p;m.wide=w;
      auto in=[&](int c,int lo){return c*s>=lo;};
      for(int i=0;i<24;i++){m.W[i]=in(wing[i][ax],w?1:2)?wi.at(rot(wing[i],ax,p)):i;
        // frame of the midge: the slot belongs to an edge; it moves rigidly with the midge at coordinate 0
        V e=wing[i];for(int&c:e)if(abs(c)==1)c=0;m.M[i]=in(e[ax],w?1:2)?wi.at(rot(wing[i],ax,p)):i;}
      for(int i=0;i<48;i++)m.C[i]=in(cen[i][ax],w?1:2)?ci.at(rot(cen[i],ax,p)):i;
      mv.push_back(m);}
    assert(mv.size()==(WQ?28:24));}
  string name(const Mv&m)const{const char*n[2]={"RUF","LDB"};string r(1,n[m.side<0][m.ax]);if(m.wide)r+="w";r+=m.pw==2?"2":m.pw==3?"'":"";return r;}
};
