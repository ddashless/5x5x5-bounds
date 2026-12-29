// Stage 2 distances: 8 of the 16 t-centres and 8 of the 16 x-centres on the side faces belong to R/L; wing parity. 331,273,800 positions.
#include "s23.h"
#include "s2.h"
int main(){const int T=4;S2 s;vector<u8> d(s.N,255);vector<u32> cur{s.goal};d[s.goal]=0;for(int n=1;cur.size();n++){vector<vector<u32>> pt(T);atomic<size_t> ci{0};vector<thread> th;for(int t=0;t<T;t++)th.emplace_back([&,t]{for(;;){size_t b=ci.fetch_add(1024);if(b>=cur.size())break;for(size_t i=b;i<min(cur.size(),b+1024);i++){u32 bf[32];int nb=0;for(size_t j=0;j<Q.mv.size();j++){bf[nb]=s.go(cur[i],j);__builtin_prefetch(&d[bf[nb++]]);}for(int k=0;k<nb;k++)if(__atomic_load_n(&d[bf[k]],__ATOMIC_RELAXED)==255&&__atomic_exchange_n(&d[bf[k]],(u8)n,__ATOMIC_RELAXED)==255)pt[t].push_back(bf[k]);}}});for(auto&x:th)x.join();cur.clear();for(auto&p:pt){cur.insert(cur.end(),p.begin(),p.end());vector<u32>().swap(p);}printf("%d: %zu\n",n,cur.size());fflush(stdout);}
  FILE*f=fopen("t2.bin","wb");fwrite(d.data(),1,s.N,f);fclose(f);}
