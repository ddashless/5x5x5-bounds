// Join of edge steps 4 and 5 with a tree of shared ancestors. State (X,D): X = low to high wing map (even), D = midge to low wing map, sign bit = parity of D.
// Every X at distance d has an ancestor A at distance a on a shortest way home. If D is not solved from A within T-(d-a), it is on the list of A.
// The big lists are built once per A and pushed down to all X that use A. usage: anc6 T d levels(e.g. 9,7,5) topwords frac part/n threads. One distance d of X per run.
#include "e5.h"
#include <sys/mman.h>
#include <unordered_set>
#include <sstream>
static u8* big(size_t n){u8*p=(u8*)mmap(0,((n+64)|((1<<21)-1))+1,3,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);madvise(p,n,14);return p;}
static u8* load(const char*f){u8*d=big(FC[0]);FILE*h=fopen(f,"rb");if(!h||fread(d,1,FC[0],h)!=FC[0])abort();fclose(h);return d;}
static inline u64 pk(P p){u64 lo=_pext_u64(_mm_cvtsi128_si64(p),0x0f0f0f0f0f0f0f0full),hi=_pext_u64(_mm_extract_epi64(p,1),0x0f0f0f0full);return lo|hi<<32;}
static inline P upk(u64 x){return _mm_set_epi64x(_pdep_u64(x>>32,0x0f0f0f0full)|0x0f0e0d0c00000000ull,_pdep_u64(x&0xffffffff,0x0f0f0f0f0f0f0f0full));}
static inline __m512i four(const u64*x){__m512i a=_mm512_setzero_si512();a=_mm512_inserti32x4(a,upk(x[0]),0);a=_mm512_inserti32x4(a,upk(x[1]),1);a=_mm512_inserti32x4(a,upk(x[2]),2);return _mm512_inserti32x4(a,upk(x[3]),3);}
static inline __m128i rnk4(__m512i v){ // four ranks at once, equal to rnk()
  __m512i c=v,s=v;const __m512i one=_mm512_set1_epi8(1);const __m512i ff=_mm512_set1_epi8(0x7f);
#define ST(k) {__mmask64 m=_mm512_cmplt_epi8_mask(_mm512_bslli_epi128(v,k),v)&(0x0001000100010001ull*(u16)(0x0fff&(0xffff<<k)));c=_mm512_mask_sub_epi8(c,m,c,one);}
  ST(1)ST(2)ST(3)ST(4)ST(5)ST(6)ST(7)ST(8)ST(9)ST(10)ST(11)
  (void)s;c=_mm512_maskz_mov_epi8(0x0fff0fff0fff0fffull,c);
  const __m512i w1=_mm512_broadcast_i32x4(_mm_setr_epi8(11,1,9,1,7,1,5,1,3,1,1,1,0,0,0,0)),w2=_mm512_broadcast_i32x4(_mm_setr_epi16(90,1,30,1,2,1,0,0)),w3=_mm512_broadcast_i32x4(_mm_setr_epi32(40320,24,1,0));
  __m512i r=_mm512_mullo_epi32(_mm512_madd_epi16(_mm512_maddubs_epi16(c,w1),w2),w3);r=_mm512_add_epi32(r,_mm512_bsrli_epi128(r,8));r=_mm512_add_epi32(r,_mm512_bsrli_epi128(r,4));
  return _mm512_castsi512_si128(_mm512_permutexvar_epi32(_mm512_setr_epi32(0,4,8,12,0,0,0,0,0,0,0,0,0,0,0,0),r));}
struct W{P l,m;u8 len,sn;};
struct Node{u32 r,path,par;u8 np;}; // r = canonical (X,sign); path = moves to the parent, 5 bits each; par = index in the parent level
int main(int ac,char**av){const int T=atoi(av[1]),DX=atoi(av[2]);vector<int> lv{DX};{stringstream ss(av[3]);string z;while(getline(ss,z,','))lv.push_back(atoi(z.c_str()));}const int MW=atoi(av[4]);const double frac=atof(av[5]);int pi=0,pn=1;sscanf(av[6],"%d/%d",&pi,&pn);const int TH=atoi(av[7]),RD=getenv("RD")?atoi(getenv("RD")):6;const string out=getenv("OUT")?getenv("OUT"):"res";
  auto t0=chrono::steady_clock::now();auto sec=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  Edge E;const u32 N=FC[0];u8*t4=load("t4s.bin"),*t5=load("t5.bin");const int nm=E.mv.size();
  auto sg=[](u32 q){int s=0;for(int i=1;i<12;i++)s+=q/FC[i],q%=FC[i];return s&1;};
  {mt19937 g(1);for(int i=0;i<100000;i++){u32 r[4],o[4];u64 x[4];for(int k=0;k<4;k++)r[k]=g()%N,x[k]=pk(unr(r[k]));_mm_storeu_si128((__m128i*)o,rnk4(four(x)));for(int k=0;k<4;k++)if(o[k]!=r[k]||rnk(unr(r[k]))!=r[k]){puts("rank test failed");return 1;}}}
  auto ev=[&](u32 r){P x=unr(r&~1u);return sg(r&~1u)?unr(r|1):x;};
  vector<int> ms;vector<P> li(nm);for(int i=0;i<nm;i++){auto&m=E.mv[i];ms.push_back(sg(rnk(m.l))^sg(rnk(m.m)));li[i]=inv(m.l);}
  const int ns=E.sy.size();vector<vector<int>> smv(ns,vector<int>(nm,-1));for(int k=0;k<ns;k++)for(int j=0;j<nm;j++){auto&m=E.mv[j];auto cj=[&](P x){return cmp_(cmp_(E.sy[k][0],x),E.sy[k][1]);};bool f=E.swp[k];for(int q=0;q<nm;q++)if(eq(cj(m.m),E.mv[q].m)&&eq(cj(f?m.h:m.l),E.mv[q].l)&&eq(cj(f?m.l:m.h),E.mv[q].h))smv[k][j]=q;if(smv[k][j]<0)abort();}
  auto sym=[&](int k,P X){P y=cmp_(cmp_(E.sy[k][0],X),E.sy[k][1]);return E.swp[k]?inv(y):y;};
  auto mvx=[&](int j,P x){return cmp_(cmp_(E.mv[j].h,x),li[j]);};auto t4of=[&](P x,int s){return (int)t4[(rnk(x)&~1u)|s];};
  auto canon=[&](P x,int s,int&ck){u32 cb=~0u;for(int k=0;k<ns;k++){u32 v=(rnk(sym(k,x))&~1u)|s;if(v<cb)cb=v,ck=k;}return cb;};
  u64 h[2][40]={};{vector<array<array<u64,40>,2>> hh(TH);atomic<u32> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{hh[t]={};for(;;){u32 b=ni.fetch_add(1<<18);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<18));r++)hh[t][sg(r)][t5[r]]++;}});for(auto&x:th)x.join();for(auto&x:hh)for(int s=0;s<2;s++)for(int i=0;i<40;i++)h[s][i]+=x[s][i];}
  int m5=0;for(int i=0;i<40;i++)if(h[0][i]+h[1][i])m5=i;auto tail=[&](int s,int t){u64 c=0;for(int i=max(t,0);i<=m5;i++)c+=h[s][i];return c;};
  auto hsh=[](u32 x){u64 z=x*0x9e3779b97f4a7c15ull;z^=z>>31;z*=0xbf58476d1ce4e5b9ull;return z^z>>29;};
  if(T-DX+1>m5){puts("nothing to do");return 0;}
  // the forest: every node goes to the ancestor of smallest hash among RD random shortest ways
  const int NL=lv.size();vector<vector<Node>> F(NL);
  auto parent=[&](Node&n,int from,int to,mt19937&g){P X=ev(n.r);u64 bh=~0ull;u32 best=0;for(int q=0;q<RD;q++){P x=X;int s=n.r&1,c=0,pm[8];for(;from-c>to;){int r0=g()%nm;bool ok=false;for(int z=0;z<nm;z++){int j=(r0+z)%nm;P y=mvx(j,x);int s2=s^ms[j];if(t4of(y,s2)==from-c-1){x=y;s=s2;pm[c++]=j;ok=true;break;}}if(!ok)abort();}
      int ck=0;u32 cb=canon(x,s,ck);u64 hv=hsh(cb);if(hv<bh){bh=hv;best=cb;n.path=0;n.np=c;n.par=ck;for(int i=0;i<c;i++)n.path|=(u32)pm[i]<<(5*i);}}return best;};
  // a child keeps its canonical r; the parent's frame differs by symmetry k, so the child is replaced by its image under k and the path is mapped too
  {vector<u8> cov;if(getenv("COV")){cov.resize(N);FILE*f=fopen(getenv("COV"),"rb");if(!f||fread(cov.data(),1,N,f)!=N)abort();fclose(f);}/* classes that cov4.cpp leaves out */vector<vector<u32>> p(TH);atomic<u32> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{for(;;){u32 b=ni.fetch_add(1<<16);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<16));r++){if(t4[r]!=DX)continue;if(frac<1&&(double)(hsh(r+77)>>11)/(1ull<<53)>=frac)continue;P X=ev(r);bool c=true;for(int k=0;k<ns&&c;k++)c=((rnk(sym(k,X))&~1u)|(r&1))>=r;if(c&&(cov.empty()||!cov[r]))p[t].push_back(r);}}});for(auto&x:th)x.join();for(auto&v:p)for(u32 r:v)F[0].push_back({r,0,0,0});sort(F[0].begin(),F[0].end(),[](auto&a,auto&b){return a.r<b.r;});}
  vector<vector<u32>> pr(NL);for(int l=0;l+1<NL;l++){auto&A=F[l];pr[l].resize(A.size());atomic<size_t> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{for(;;){size_t b=ni.fetch_add(1024);if(b>=A.size())break;for(size_t i=b;i<min(A.size(),b+1024);i++){mt19937 g(A[i].r);pr[l][i]=parent(A[i],lv[l],lv[l+1],g);}}});for(auto&x:th)x.join();vector<u32> u=pr[l];sort(u.begin(),u.end());u.erase(unique(u.begin(),u.end()),u.end());for(u32 r:u)F[l+1].push_back({r,0,0,0});}
  // children lists: ch[l][parent index] = (child index, symmetry)
  vector<vector<vector<pair<u32,u8>>>> ch(NL);for(int l=0;l+1<NL;l++){ch[l].resize(F[l+1].size());for(size_t i=0;i<F[l].size();i++){size_t q=lower_bound(F[l+1].begin(),F[l+1].end(),pr[l][i],[](const Node&a,u32 r){return a.r<r;})-F[l+1].begin();ch[l][q].push_back({(u32)i,(u8)F[l][i].par});}}
  vector<u32> tops;for(size_t i=0;i<F[NL-1].size();i++)tops.push_back(i);shuffle(tops.begin(),tops.end(),mt19937(3));if(pn>1){vector<u32> z;for(size_t i=pi;i<tops.size();i+=pn)z.push_back(tops[i]);tops.swap(z);}
  printf("target %d distance %d; nodes",T,DX);for(int l=0;l<NL;l++)printf(" at %d: %zu",lv[l],F[l].size());printf("; tops here %zu; %.0fs\n",tops.size(),sec());fflush(stdout);
  vector<u64> base[2][40];auto need=[&](int s,int t)->vector<u64>&{auto&B=base[s][t];if(B.empty()&&tail(s,t)){vector<vector<u64>> p(TH);atomic<u32> ni{0};vector<thread> th;for(int k=0;k<TH;k++)th.emplace_back([&,k]{p[k].reserve(tail(s,t)/TH*1.15);for(;;){u32 b=ni.fetch_add(1<<18);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<18));r++)if(t5[r]>=t&&sg(r)==s)p[k].push_back(pk(unr(r)));}});for(auto&x:th)x.join();B.reserve(tail(s,t));for(auto&v:p){B.insert(B.end(),v.begin(),v.end());vector<u64>().swap(v);}}return B;};
  atomic<u64> look{0},open{0},nw{0};vector<atomic<u64>> lk(NL),sz(NL),cn(NL);vector<vector<array<u32,2>>> left(TH);
  // bit maps "t5 > lim" for one parity: r and r^1 have opposite parity, so r/2 is enough. 30 MB instead of 479 MB, so mostly in cache
  vector<u64*> bms(80,nullptr);mutex bmu;auto BM=[&](int par,int lim)->const u64*{lim=max(0,min(lim,39));u64*&p=bms[par*40+lim];if(u64*z=__atomic_load_n(&p,__ATOMIC_ACQUIRE))return z;lock_guard<mutex> g(bmu);if(p)return p;u64*z=(u64*)big(N/16+64);for(u32 r=0;r<N;r+=2){u32 e=r|(sg(r)!=par);if(t5[e]>lim)z[r>>7]|=1ull<<(r>>1&63);}__atomic_store_n(&p,z,__ATOMIC_RELEASE);return z;};
  auto filt=[&](const u64*src,size_t n,vector<u64>&v,P l,P m,int lim){if(src!=v.data())v.resize(n);size_t o=0;const u64*b=0;__m512i ll=_mm512_broadcast_i32x4(l),mm=_mm512_broadcast_i32x4(inv(m));u32 q[64];u64 bf[64];for(size_t i=0;i<n;i+=64){int c=min<size_t>(64,n-i);memcpy(bf,src+i,8*c);for(int k=c;k<64;k++)bf[k]=bf[0];for(int k=0;k<c;k+=4){__m512i D=four(bf+k);D=_mm512_shuffle_epi8(_mm512_shuffle_epi8(ll,D),mm);_mm_storeu_si128((__m128i*)(q+k),rnk4(D));}if(!i&&c)b=BM(sg(q[0]),lim);for(int k=0;k<c;k++)__builtin_prefetch(b+(q[k]>>7));for(int k=0;k<c;k++){v[o]=bf[k];const u32 z=q[k]>>1;o+=b[z>>6]>>(z&63)&1;}}v.resize(o);look+=n;return n;};
  auto fp=[&](int sn,int lim){return lim<0?1.0:(double)tail(sn,lim+1)/(N/2);};
  // random words from (x,s) to (id,fs) of length len; every try starts afresh at the first turn. Returns false when it finds nothing.
  struct Gen{P x;int s;};
  auto one=[&](P x0,int s0,int len,int fs,mt19937&g,W&w){int budget=400;function<bool(P,P,P,int,int)> f=[&](P x,P l,P m,int u,int s)->bool{if(eq(x,E.id)&&s==fs){if(u==len){w={l,m,(u8)len,(u8)fs};return true;}if(u>0&&len-u<1)return false;}if(--budget<0)return false;int r0=g()%nm,st=1+2*(g()%(nm/2));while(__gcd(st,nm)>1)st=1+2*(g()%(nm/2));for(int z=0;z<nm;z++){int j=(r0+z*st)%nm;P y=mvx(j,x);int s2=s^ms[j];if(u+1+t4of(y,s2^fs)>len)continue;if(u+1<len&&eq(y,E.id))continue;if(f(y,cmp_(E.mv[j].l,l),cmp_(E.mv[j].m,m),u+1,s2))return true;}return false;};return f(x0,E.id,E.id,0,s0);};
  auto words=[&](u32 r,int TA,int maxw,mt19937&g,vector<W>&ws,unordered_set<u64>&seen){ws.clear();P x=ev(r);int s=r&1;vector<pair<double,array<int,2>>> o;for(int fs=0;fs<2;fs++)for(int len=t4[r^fs];len<=t4[r^fs]+4;len++){double p=fp(fs,TA-len);if(p<0.96)o.push_back({p,{len,fs}});}sort(o.begin(),o.end());for(auto&[p,q]:o){int miss=0;size_t st=ws.size();while(miss<30&&(int)ws.size()<maxw&&(int)(ws.size()-st)<maxw/2+1){W w;if(!one(x,s,q[0],q[1],g,w)){miss+=3;continue;}u64 k=pk(w.l)*0x9e3779b97f4a7c15ull^pk(w.m)*0xc2b2ae3d27d4eb4full;if(seen.insert(k).second)ws.push_back(w),miss=0;else miss++;}}nw+=ws.size();};
  // put the words first that together finish most of a random sample of the list (greedy cover); L entries are read as l0i^-1 frame through (li,mi)
  auto order=[&](vector<W>&ws,const u64*L,size_t n,P li0,P mi0,int TA,mt19937&g){const int S=8192,B=S/64;if(ws.size()<8||n<100000)return;vector<u64> smp(S);for(auto&x:smp)x=L[((u64)g()<<20^g())%n];const size_t nw=min<size_t>(ws.size(),3000);vector<u64> hit(nw*B,0);
    for(size_t i=0;i<nw;i++){auto&w=ws[i];P l=cmp_(w.l,li0),mi=inv(cmp_(w.m,mi0));for(int k=0;k<S;k++)if(t5[rnk(cmp_(cmp_(l,upk(smp[k])),mi))]<=TA-w.len)hit[i*B+k/64]|=1ull<<(k&63);}
    vector<u64> left(B,~0ull);vector<char> used(nw,0);vector<W> r;bool cut=false;for(int z=0;z<400;z++){int bg=0,bi=-1;for(size_t i=0;i<nw;i++)if(!used[i]){int c=0;for(int b=0;b<B;b++)c+=__builtin_popcountll(hit[i*B+b]&left[b]);if(c>bg)bg=c,bi=i;}if(bi<0)break;int lf=0;for(int b=0;b<B;b++)lf+=__builtin_popcountll(left[b]);if(z>=8&&bg<0.02*lf){cut=true;break;}used[bi]=1;r.push_back(ws[bi]);for(int b=0;b<B;b++)left[b]&=~hit[(size_t)bi*B+b];}
    if(!cut)for(size_t i=0;i<ws.size();i++)if(i>=nw||!used[i])r.push_back(ws[i]);ws.swap(r);};
  // go down: list L (frame of node i at level l), all entries still open
  function<void(int,u32,pair<u32,u8>,int,const vector<u64>&,int,mt19937&)> down1=[&](int l,u32 i,pair<u32,u8> ck,int TA,const vector<u64>&L,int t,mt19937&g){auto[c,k]=ck;{Node&n=F[l-1][c];P x=ev(n.r);P y=sym(k,x);int s=n.r&1;u32 cr=(rnk(y)&~1u)|s;P u=y,ul=E.id,um=E.id;for(int z=0;z<n.np;z++){int j=smv[k][n.path>>(5*z)&31];u=mvx(j,u);ul=cmp_(E.mv[j].l,ul);um=cmp_(E.mv[j].m,um);s^=ms[j];}if(((rnk(u)&~1u)|(u32)s)!=F[l][i].r)abort();
      P uli=inv(ul);vector<u64> R(L.size());for(size_t z=0;z<L.size();z++)R[z]=pk(cmp_(cmp_(uli,upk(L[z])),um));int T2=TA+n.np;
      // cr is the image of the child in the parent's frame; the child's own children are in the frame of n.r, so go back by the inverse symmetry below
      vector<W> ws;unordered_set<u64> seen;size_t under=l-1?ch[l-2][c].size():0;int tot=0;for(int rep=0;R.size()&&rep<(l-1?8:12);rep++){int want=16<<min(rep,8);const size_t was=R.size();words(cr,T2,R.size()>300000?want*8:want,g,ws,seen);if(ws.empty())break;if(R.size()>300000){order(ws,R.data(),R.size(),E.id,E.id,T2,g);if((int)ws.size()>want)ws.resize(want);}for(auto&w:ws){lk[l-1]+=filt(R.data(),R.size(),R,w.l,w.m,T2-w.len);tot++;if(R.empty())break;}if(l-1&&(R.size()*under<400*ws.size()||R.size()*4>was*3))break;}
      cn[l-1]++;sz[l-1]+=R.size();if(R.empty())return;
      // back to the frame of n.r: slots by the inverse of k; with a swap, D (midge to low) becomes X D
      auto back=[&](P D){P e=E.swp[k]?cmp_(y,D):D;return cmp_(cmp_(E.sy[k][1],e),E.sy[k][0]);};for(auto&v:R)v=pk(back(upk(v)));
      if(l==1){open+=R.size();for(u64 v:R)left[t].push_back({n.r,rnk(upk(v))});}else for(auto&q:ch[l-2][c])down1(l-1,c,q,T2,R,t,g);}};
  size_t dn=0;for(u32 ti:tops){u32 r=F[NL-1][ti].r;const int TA=T-(DX-lv[NL-1]);mt19937 g(r);vector<W> ws;unordered_set<u64> seen;words(r,TA,MW,g,ws,seen);if(ws.empty())abort();size_t b0=0;for(size_t i=0;i<ws.size();i++)if(fp(ws[i].sn,TA-ws[i].len)<fp(ws[b0].sn,TA-ws[b0].len))b0=i;W w0=ws[b0];auto&B=need(w0.sn,TA-w0.len+1);P l0i=inv(w0.l),m0=w0.m,m0i=inv(m0);
    {W w=ws[b0];ws.erase(ws.begin()+b0);order(ws,B.data(),B.size(),l0i,m0i,TA,g);ws.insert(ws.begin(),w);b0=0;}vector<vector<u64>> LL(TH);atomic<size_t> ni{0};vector<thread> th;const size_t CH=1<<20;for(int t=0;t<TH;t++)th.emplace_back([&,t]{vector<u64> v;for(;;){size_t b=ni.fetch_add(CH);if(b>=B.size())break;size_t n=min(CH,B.size()-b);const u64*src=&B[b];bool f=true;for(size_t k=0;k<ws.size();k++){if(k==b0)continue;auto&w=ws[k];lk[NL-1]+=filt(f?src:v.data(),f?n:v.size(),v,cmp_(w.l,l0i),cmp_(w.m,m0i),TA-w.len);f=false;if(v.empty())break;}if(f)v.assign(src,src+n);for(u64 x:v)LL[t].push_back(pk(cmp_(cmp_(l0i,upk(x)),m0)));}});for(auto&x:th)x.join();
    vector<u64> L;for(auto&v:LL)L.insert(L.end(),v.begin(),v.end());cn[NL-1]++;sz[NL-1]+=L.size();
    if(L.size()){auto&C=ch[NL-2][ti];atomic<size_t> ci{0};auto&all=C;vector<thread> t2;
      // children in parallel: each thread calls down() on one child at a time through a private copy of the child list
      for(int t=0;t<TH;t++)t2.emplace_back([&,t]{mt19937 g2(r+t+1);for(;;){size_t c=ci++;if(c>=all.size())break;down1(NL-1,ti,all[c],TA,L,t,g2);}});for(auto&x:t2)x.join();}
    dn++;if(dn%max<size_t>(1,tops.size()/20)==0||tops.size()<40){fprintf(stderr,"%zu/%zu tops, open %llu, %.0fs; per level (deep first) nodes/left/lookups",dn,tops.size(),(unsigned long long)open.load(),sec());for(int l=NL-1;l>=0;l--)fprintf(stderr," %llu/%llu/%.3g",(unsigned long long)cn[l].load(),(unsigned long long)sz[l].load(),(double)lk[l].load());fprintf(stderr,"\n");}}
  printf("T %d distance %d part %d/%d: open %llu, X done %zu, words %llu, %.0fs; per level nodes/left/lookups",T,DX,pi,pn,(unsigned long long)open.load(),pn==1?F[0].size():(size_t)0,(unsigned long long)nw.load(),sec());for(int l=NL-1;l>=0;l--)printf(" %llu/%llu/%.3g",(unsigned long long)cn[l].load(),(unsigned long long)sz[l].load(),(double)lk[l].load());puts("");
  FILE*f=fopen((out+"/anc2."+to_string(T)+"."+to_string(DX)+"."+to_string(pi)+"-"+to_string(pn)).c_str(),"wb");for(auto&v:left)fwrite(v.data(),8,v.size(),f);fclose(f);}
