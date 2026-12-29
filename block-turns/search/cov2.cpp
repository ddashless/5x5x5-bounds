// Which step 2 positions must be checked, if the last turn m of step 1 (a wide quarter turn of R,L,F or B) may be replaced by its reverse?
// Then a position x may be left out when x times each of Rw2, Lw2, Fw2, Bw2 is checked. Greedy choice, hardest first. Writes cov2.bin: 1 = may be left out.
#include "s23.h"
#include "s2.h"
int main(){S2 z;const u32 N=S2::N;vector<u8> d(N),o(N,0);{FILE*f=fopen("t2.bin","rb");if(fread(d.data(),1,N,f)!=N)abort();fclose(f);}
 vector<int> T;for(size_t j=0;j<Q.mv.size();j++){auto&m=Q.mv[j];if(m.wide&&m.pw==2&&m.ax!=1){T.push_back(j);printf("%s ",Q.name(m).c_str());}}puts("");
 vector<pair<u64,u32>> v;u64 cl[20]={},ex[20]={},self[20]={};
 vector<vector<u32>> by(20);for(u32 x=0;x<N;x++){if(d[x]<9)continue;bool c=1;for(int k=1;k<16&&c;k++)c=z.sym(x,k)>=x;if(c)by[d[x]].push_back(x);}
 auto canon=[&](u32 x){u32 b=x;for(int i=1;i<16;i++)b=min(b,z.sym(x,i));return b;};
 for(int l=13;l>=9;l--){cl[l]=by[l].size();u64 deg[6]={};vector<pair<int,u32>> w;for(u32 x:by[l]){int k=0;for(int j:T){u32 y=z.go(x,j);k+=d[y]==l;}w.push_back({k,x});deg[k]++;}sort(w.begin(),w.end());for(auto[k,x]:w){bool ok=1;for(int j:T){u32 c=canon(z.go(x,j));if(c==x){ok=0;self[l]++;break;}if(o[c]){ok=0;break;}}if(ok)o[x]=1,ex[l]++;}
  printf("dist %d classes %llu left out %llu to check %llu (own neighbour %llu); neighbours at same distance 0..4: %llu %llu %llu %llu %llu\n",l,cl[l],ex[l],cl[l]-ex[l],self[l],deg[0],deg[1],deg[2],deg[3],deg[4]);}
 // independent test on every position
 u64 bad=0;for(u32 x=0;x<N;x++)if(d[x]>=9&&o[canon(x)])for(int j:T)if(o[canon(z.go(x,j))])bad++;printf("both left out: %llu\n",bad);FILE*f=fopen("cov2.bin","wb");fwrite(o.data(),1,N,f);fclose(f);}
