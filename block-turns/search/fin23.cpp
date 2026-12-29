// Finish for the step 2 positions x that t23 leaves open. usage: LIST=file fin23 T words
// Three ways to close a pair (x,y), y = placement of the low wings for the labelling c0:
// A. a word of x brings (c0,y) within T;  B. (x,y) times each of Rw2,Lw2,Fw2,Bw2 is solved within T by some word (last turn of step 1 reversed);
// C. relabel two middle edges: swap low and high of the pieces in slots e,f. It is not known which wings belong to them, so every y' = y with two low
//    slots exchanged for two high slots (66*66 of them) must be within T for the labelling with e,f flipped.
#include "s23.h"
#include "s2.h"
#include <sys/mman.h>
#include <fcntl.h>
typedef array<u8,24> P24;struct W{P24 w,m;u8 len;};
static u64 mix(u64 z){z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;return z^(z>>31);}
struct Rng{u64 s;u64 operator()(){s^=s<<13;s^=s>>7;s^=s<<17;return (s*0x2545F4914F6CDD1Dull)>>20;}};
static P24 comp(const P24&b,const P24&a){P24 r;for(int i=0;i<24;i++)r[i]=b[a[i]];return r;}
int main(int ac,char**av){setvbuf(stdout,0,_IOLBF,0);const int T=atoi(av[1]),NW=atoi(av[2]),TH=4;S3 s;S2 z;const u32 NY=s.NY;const size_t RB=(NY+1)/2;const int NM=Q.mv.size();P24 ID;iota(ID.begin(),ID.end(),0);
  vector<u8> d2(S2::N);{FILE*f=fopen("t2.bin","rb");if(!f||fread(d2.data(),1,S2::N,f)!=S2::N)abort();fclose(f);}int fd=open("t3.bin",O_RDONLY);const u8*d3=(const u8*)mmap(0,2048*RB,PROT_READ,MAP_SHARED|MAP_POPULATE,fd,0);if(d3==MAP_FAILED)abort();
  auto at=[&](int c,u32 y){u32 r=s.rk(y);return d3[(size_t)c*RB+r/2]>>(r%2*4)&15;};vector<int> HT;for(int j=0;j<NM;j++){auto&q=Q.mv[j];if(q.wide&&q.pw==2&&q.ax!=1)HT.push_back(j);}if(HT.size()!=4)abort();
  auto par=[&](u64 n,auto f){atomic<u64> i{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{for(;;){u64 a=i++;if(a>=n)break;f(a,t);}});for(auto&x:th)x.join();};
  auto words=[&](u32 x,int n){vector<vector<W>> p(64);par(64,[&](u64 q,int){Rng g{mix(q*77+x)|1};auto&v=p[q];int e=0;size_t tries=0,cap=n/64;for(;tries<cap*3&&v.size()<cap;tries++){e=tries<cap/50?0:tries<cap/5?1:tries<cap?2:3;const int len=d2[x]+e;W w{ID,ID,(u8)len};if(len>T)continue;u32 y=x;bool ok=true;for(int r=len;r>0&&ok;r--){ok=false;int r0=g()%NM,sp=1+2*(g()%14);while(sp%7==0)sp=1+2*(g()%14);for(int k=0;k<NM;k++){int j=(r0+k*sp)%NM;u32 u=z.go(y,j);if(d2[u]>r-1)continue;y=u;w.w=comp(s.wp[j],w.w);w.m=comp(s.mp[j],w.m);ok=true;break;}}if(ok&&y==z.goal)v.push_back(w);}});
    vector<W> r;for(auto&v:p)r.insert(r.end(),v.begin(),v.end());auto ky=[](const W&a){return make_tuple(a.len,a.w,a.m);};sort(r.begin(),r.end(),[&](const W&a,const W&b){return ky(a)<ky(b);});r.erase(unique(r.begin(),r.end(),[&](const W&a,const W&b){return a.w==b.w&&a.m==b.m;}),r.end());mt19937 g(5);for(size_t i=0;i<r.size();){size_t j=i;while(j<r.size()&&r[j].len==r[i].len)j++;shuffle(r.begin()+i,r.begin()+j,g);i=j;}return r;};
  // drop from A every y that some word solves in time
  auto filt=[&](vector<u32>&A,const vector<W>&ws,int c,size_t lim){for(size_t i=0;i<ws.size()&&i<lim&&!A.empty();i++){auto&w=ws[i];int c1=S3::cmove(c,w.m);const u8*r3=d3+(size_t)c1*RB;const int al=T-w.len;size_t m=0;u32 t1[4096],t2[4096];const bool tab=A.size()>3000;if(tab){t1[0]=t2[0]=0;for(int q=1;q<4096;q++){int b=__builtin_ctz(q);t1[q]=t1[q&(q-1)]|1u<<w.w[b];t2[q]=t2[q&(q-1)]|1u<<w.w[b+12];}}
      for(u32 y:A){u32 v=tab?t1[y&4095]|t2[y>>12]:S3::mapmask(y,w.w);u32 r=s.rk(v);if((r3[r/2]>>(r%2*4)&15)>al)A[m++]=y;}A.resize(m);}};
  ifstream in(getenv("LIST"));u32 x;int bad=0,nx=0;while(in>>x){nx++;auto ws=words(x,NW);vector<float> v(2048,0);{// labelling: smallest expected rest after 200 words on 2000 random y
      vector<u32> smp;mt19937 g(9);for(int i=0;i<4000;i++)smp.push_back(s.un[g()%NY]);par(2048,[&](u64 c,int){vector<u32> A=smp;filt(A,ws,c,min<size_t>(ws.size(),60));v[c]=A.size();});}
    vector<int> o(2048);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int a,int b){return v[a]<v[b];});const int NC=16;vector<vector<u32>> res(NC);par(NC,[&](u64 i,int){res[i]=s.un;filt(res[i],ws,o[i],min<size_t>(ws.size(),20000));});int bi=0;for(int i=0;i<NC;i++)if(res[i].size()<res[bi].size())bi=i;const int c0=o[bi];vector<u32> A=res[bi];const size_t a0=A.size();
    {vector<vector<u32>> pt(TH*4);for(size_t i=0;i<A.size();i++)pt[i%pt.size()].push_back(A[i]);par(pt.size(),[&](u64 i,int){filt(pt[i],ws,c0,ws.size());});A.clear();for(auto&p:pt)A.insert(A.end(),p.begin(),p.end());}const size_t a1=A.size();
    if(A.size()){vector<vector<W>> wj;for(int j:HT)wj.push_back(words(z.go(x,j),NW));vector<char> k(A.size(),1);par(A.size(),[&](u64 i,int){bool all=true;for(int h=0;h<4&&all;h++){int j=HT[h];vector<u32> B{S3::mapmask(A[i],s.wp[j])};filt(B,wj[h],S3::cmove(c0,s.mp[j]),wj[h].size());all=B.empty();}k[i]=!all;});size_t m=0;for(size_t i=0;i<A.size();i++)if(k[i])A[m++]=A[i];A.resize(m);}const size_t a2=A.size();
    if(A.size()){vector<char> k(A.size(),1);par(A.size(),[&](u64 i,int){u32 y=A[i];int f=S3::full(c0);vector<int> lo,hi;for(int b=0;b<24;b++)(y>>b&1?lo:hi).push_back(b);if(lo.size()!=12)abort();for(int e=0;e<12&&k[i];e++)for(int g=0;g<e&&k[i];g++){int c=(f^1<<e^1<<g)&2047;if(S3::full(c)!=(f^1<<e^1<<g))abort();vector<u32> B;for(int a=0;a<12;a++)for(int b=0;b<a;b++)for(int p=0;p<12;p++)for(int q=0;q<p;q++)B.push_back(y^1u<<lo[a]^1u<<lo[b]^1u<<hi[p]^1u<<hi[q]);filt(B,ws,c,ws.size());if(B.empty())k[i]=0;}});size_t m=0;for(size_t i=0;i<A.size();i++)if(k[i])A[m++]=A[i];A.resize(m);}
    printf("x %u dist %d words %zu labelling %d: open after 20000 words %zu, all words %zu, reversed last turn %zu, relabelling %zu\n",x,d2[x],ws.size(),c0,a0,a1,a2,A.size());bad+=!A.empty();}
  printf("FIN T %d: x %d, open %d\n",T,nx,bad);}
