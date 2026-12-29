// Upper bounds for all 12! positions of stage 5 (low and high wings already together), by words that keep them together.
#include "e5.h"
int main(int ac,char**av){int HL=atoi(av[1]),ml=atoi(av[2]),np=atoi(av[3]),tries=atoi(av[4]),T=4;Edge E;auto M=macros(E,HL,ml);const u32 N=FC[0];vector<u8> d(N,255);
  struct A{P l,mi;};vector<A> a(M.size());for(size_t i=0;i<M.size();i++)a[i]={M[i].l,inv(M[i].m)};vector<int> end(20,0);for(int l=0;l<20;l++)end[l]=lower_bound(M.begin(),M.end(),l+1,[](const Mac&m,int v){return m.len<v;})-M.begin();
  auto act=[&](P D,const A&x){return cmp_(cmp_(x.l,D),x.mi);};auto t0=chrono::steady_clock::now();auto sec=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  vector<vector<u32>> lay{{rnk(E.id)}};d[lay[0][0]]=0;u64 tot=1;
  for(int n=1;n<=np;n++){vector<vector<u32>> pt(T);for(int l=1;l<=min(n,ml);l++){auto&S=lay[n-l];if(S.empty())continue;atomic<size_t> si{0};vector<thread> th;for(int t=0;t<T;t++)th.emplace_back([&,t]{for(;;){size_t b=si.fetch_add(16);if(b>=S.size())break;for(size_t s=b;s<min(S.size(),b+16);s++){P D=unr(S[s]);u32 buf[16];int nb=0;auto fl=[&]{for(int i=0;i<nb;i++)if(__atomic_load_n(&d[buf[i]],__ATOMIC_RELAXED)==255&&__atomic_exchange_n(&d[buf[i]],(u8)n,__ATOMIC_RELAXED)==255)pt[t].push_back(buf[i]);nb=0;};for(int i=end[l-1];i<end[l];i++){u32 r=rnk(act(D,a[i]));__builtin_prefetch(&d[r]);buf[nb++]=r;if(nb==16)fl();}fl();}}});for(auto&x:th)x.join();}
    vector<u32> nx;for(auto&p:pt)nx.insert(nx.end(),p.begin(),p.end());tot+=nx.size();size_t ev=0;for(u32 r:nx){u32 q=r;int s=0;for(int i=1;i<12;i++)s+=q/FC[i],q%=FC[i];ev+=s%2==0;}printf("%d: %zu (even %zu) %.0fs\n",n,nx.size(),ev,sec());fflush(stdout);lay.push_back(nx);}
  for(auto&l:lay)vector<u32>().swap(l);
  // one position per symmetry class
  vector<vector<u32>> rp(T);{atomic<u32> ni{0};vector<thread> th;for(int t=0;t<T;t++)th.emplace_back([&,t]{for(;;){u32 b=ni.fetch_add(1<<16);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<16));r++)if(d[r]==255){P D=unr(r);bool c=true;for(auto&s:E.sy)if(rnk(cmp_(cmp_(s[0],D),s[1]))<r){c=false;break;}if(c)rp[t].push_back(r);}}});for(auto&x:th)x.join();}
  vector<u32> R;for(auto&p:rp)R.insert(R.end(),p.begin(),p.end());sort(R.begin(),R.end());printf("classes open %zu %.0fs\n",R.size(),sec());fflush(stdout);
  mt19937 g(1);for(int l=1;l<=ml;l++)shuffle(a.begin()+end[l-1],a.begin()+end[l],g);
  for(int n=np+1;R.size()&&n<30;n++){vector<vector<u32>> lf(T),hit(T);atomic<size_t> ri{0};size_t tr=R.size()<200000?1u<<30:R.size()<3000000?tries*10:tries;vector<thread> th;
    for(int t=0;t<T;t++)th.emplace_back([&,t]{for(;;){size_t b=ri.fetch_add(256);if(b>=R.size())break;for(size_t q=b;q<min(R.size(),b+256);q++){P D=unr(R[q]);bool ok=false;size_t used=0;for(int l=1;l<=min(ml,n)&&!ok&&used<tr;l++)for(int i=end[l-1];i<end[l]&&!ok&&used<tr;){u32 bf[8];int m=min(8,end[l]-i);for(int j=0;j<m;j++){bf[j]=rnk(act(D,a[i+j]));__builtin_prefetch(&d[bf[j]]);}for(int j=0;j<m;j++)ok|=__atomic_load_n(&d[bf[j]],__ATOMIC_RELAXED)<=n-l;i+=m;used+=m;}
        (ok?hit:lf)[t].push_back(R[q]);}}});
    for(auto&x:th)x.join();u64 c=0;for(auto&h:hit)for(u32 r:h){P D=unr(r);for(auto&s:E.sy){u32 y=rnk(cmp_(cmp_(s[0],D),s[1]));if(d[y]==255)d[y]=n,c++;}}
    tot+=c;R.clear();for(auto&p:lf)R.insert(R.end(),p.begin(),p.end());sort(R.begin(),R.end());printf("%d: %llu, total %llu, open classes %zu  %.0fs\n",n,(unsigned long long)c,(unsigned long long)tot,R.size(),sec());fflush(stdout);}
  FILE*f=fopen("t5.bin","wb");fwrite(d.data(),1,N,f);fclose(f);}
