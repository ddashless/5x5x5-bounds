#pragma once
struct S2{static const u32 N=12870u*12870*2;vector<u16> un;vector<u16> id;vector<array<vector<u16>,2>> mv;vector<u8> par;u32 goal;vector<array<vector<u16>,2>> sy;/*maps of the two centre sets under the 16 symmetries that keep the U/D axis*/
  static int slotOf(int i){return i/16==0?i%8:8+i%8;} // axis 0 = R,L and axis 2 = F,B
  S2(){id.assign(65536,0);for(int m=0;m<65536;m++)if(__builtin_popcount(m)==8)id[m]=un.size(),un.push_back(m);
    auto tab=[&](const int*C){array<vector<u16>,2> r;for(int o=0;o<2;o++){int p[16];for(int a=0;a<2;a++)for(int i=0;i<8;i++){int t=C[a*32+o*8+i];if(t/16==1||t%16/8!=o)abort();p[a*8+i]=slotOf(t);}r[o].resize(12870);for(int k=0;k<12870;k++){int m=un[k],q=0;while(m){q|=1<<p[__builtin_ctz(m)];m&=m-1;}r[o][k]=id[q];}}return r;};
    for(auto&m:Q.mv){int C[48];for(int i=0;i<48;i++)C[i]=m.C[i];mv.push_back(tab(C));int s=0;for(int i=0;i<24;i++)for(int j=0;j<i;j++)s+=m.W[j]>m.W[i];par.push_back(s&1);}
    goal=(id[255]*12870u+id[255])*2;
    for(int sw=0;sw<2;sw++)for(int b=0;b<8;b++){int C[48];for(int i=0;i<48;i++){V v=Q.cen[i],u;u[sw?2:0]=v[0]*(b&1?-1:1);u[1]=v[1]*(b&2?-1:1);u[sw?0:2]=v[2]*(b&4?-1:1);C[i]=Q.ci.at(u);}auto t=tab(C);if(sw)for(auto&v:t)for(auto&x:v)x=id[un[x]^65535];sy.push_back(t);}}
  u32 go(u32 x,int j)const{u32 a=x/25740,b=x/2%12870;return (mv[j][0][a]*12870u+mv[j][1][b])*2+((x&1)^par[j]);}
  u32 sym(u32 x,int k)const{u32 a=x/25740,b=x/2%12870;return (sy[k][0][a]*12870u+sy[k][1][b])*2+(x&1);}
};
