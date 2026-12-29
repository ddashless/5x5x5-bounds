// Same for steps 4+5: the last turn of step 3 is F or B by a quarter, so X may be left out when X times F2 and X times B2 are both checked.
#include "e5.h"
int main(){Edge E;const u32 N=FC[0];vector<u8> t4(N),o(N,0);{FILE*f=fopen("t4s.bin","rb");if(fread(t4.data(),1,N,f)!=N)abort();fclose(f);}
 auto sg=[](u32 q){int s=0;for(int i=1;i<12;i++)s+=q/FC[i],q%=FC[i];return s&1;};auto ev=[&](u32 r){P x=unr(r&~1u);return sg(r&~1u)?unr(r|1):x;};
 vector<int> T,ms;for(size_t j=0;j<E.mv.size();j++){auto&m=E.mv[j];ms.push_back(sg(rnk(m.l))^sg(rnk(m.m)));auto&q=Q.mv[m.mv];if(!q.wide&&q.pw==2&&q.ax==2){T.push_back(j);printf("%s ",Q.name(q).c_str());}}puts("");
 auto canon=[&](P X,int s){u32 b=~0u;for(int k=0;k<16;k++){P y=cmp_(cmp_(E.sy[k][0],X),E.sy[k][1]);if(E.swp[k])y=inv(y);b=min(b,(rnk(y)&~1u)|s);}return b;};
 vector<vector<u32>> by(20);{vector<vector<vector<u32>>> p(4,vector<vector<u32>>(20));vector<thread> th;for(int t=0;t<4;t++)th.emplace_back([&,t]{for(u64 r=(u64)N*t/4;r<(u64)N*(t+1)/4;r++)if(t4[r]>=10&&t4[r]<20&&canon(ev(r),r&1)==r)p[t][t4[r]].push_back(r);});for(auto&x:th)x.join();for(auto&q:p)for(int l=0;l<20;l++)by[l].insert(by[l].end(),q[l].begin(),q[l].end());}
 auto nb=[&](u32 r,int j){P x=cmp_(cmp_(E.mv[j].h,ev(r)),inv(E.mv[j].l));int s=(r&1)^ms[j];return canon(x,s);};
 for(int l=13;l>=10;l--){u64 ex=0,self=0,deg[4]={};vector<pair<int,u32>> w;for(u32 r:by[l]){int k=0;for(int j:T)k+=t4[nb(r,j)]==l;deg[k]++;w.push_back({k,r});}sort(w.begin(),w.end());for(auto[k,r]:w){bool ok=1;for(int j:T){u32 c=nb(r,j);if(c==r){ok=0;self++;break;}if(o[c]){ok=0;break;}}if(ok)o[r]=1,ex++;}
  printf("dist %d classes %zu left out %llu to check %llu (own neighbour %llu); same distance 0,1,2: %llu %llu %llu\n",l,by[l].size(),(unsigned long long)ex,(unsigned long long)(by[l].size()-ex),(unsigned long long)self,(unsigned long long)deg[0],(unsigned long long)deg[1],(unsigned long long)deg[2]);fflush(stdout);}
 // independent test on every position at distance 10 or more
 atomic<u64> bad{0},cnt{0};{vector<thread> th;for(int t=0;t<4;t++)th.emplace_back([&,t]{for(u64 r=(u64)N*t/4;r<(u64)N*(t+1)/4;r++)if(t4[r]>=10&&t4[r]<20&&o[canon(ev(r),r&1)]){cnt++;for(int j:T)if(o[nb(r,j)])bad++;}});for(auto&x:th)x.join();}printf("positions left out %llu, both left out %llu\n",(unsigned long long)cnt,(unsigned long long)bad);
 FILE*f=fopen("cov4.bin","wb");fwrite(o.data(),1,N,f);fclose(f);}
