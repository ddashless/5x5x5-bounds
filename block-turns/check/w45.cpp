// Separate repeat of 5x5x5 steps 4+5 within T moves, only for the positions X that the cover file keeps. Shares no code with anc6.cpp.
// Puzzle model from v45.cpp (cubies by coordinates). Tables t4s.bin and t5.bin were checked entry by entry by v45.cpp (parts A and B).
// usage: w45 dir T check                 test of the cover file: no two neighbours (half turn of F or B) may both be left out
//        w45 dir T dist top part/n [tops] full run for one distance: every D for every kept X
#include <bits/stdc++.h>
// Every word used is a real solution of X: the walk ends only when X is the solved arrangement. t4s only guides it.
#include <immintrin.h>
#include <thread>
#include <atomic>
using namespace std;typedef uint8_t u8;typedef uint32_t u32;typedef uint64_t u64;typedef __m128i P;const int N=479001600;const int TH=4;
static P mul(P a,P b){return _mm_shuffle_epi8(a,b);} // first b, then a
static array<u8,16> ar(P p){array<u8,16> a;memcpy(&a,&p,16);return a;}static P pk(const array<u8,16>&a){P p;memcpy(&p,&a,16);return p;}
static P iv(P p){auto a=ar(p);array<u8,16> r;for(int i=0;i<16;i++)r[a[i]]=i;return pk(r);}
static u32 F[13];
static u32 rk(P p){auto a=ar(p);u32 seen=0,r=0;for(int i=0;i<12;i++){r=r*(12-i)+a[i]-__builtin_popcount(seen&((1u<<a[i])-1));seen|=1u<<a[i];}return r;}
static P un(u32 r){int d[12];for(int i=11;i>=0;i--){d[i]=r%(12-i);r/=12-i;}array<u8,16> a;for(int i=0;i<16;i++)a[i]=i;u32 fr=4095;for(int i=0;i<12;i++){int v=__builtin_ctz(_pdep_u32(1u<<d[i],fr));a[i]=v;fr^=1u<<v;}return pk(a);}
static int par(P p){auto a=ar(p);int s=0;for(int i=0;i<12;i++)for(int j=0;j<i;j++)s^=a[j]>a[i];return s;}
typedef array<int,3> C;
struct M{P l,h,m,li,mi;int sg;bool outer;int ax,side;};vector<M> mv;
static C turn(C c,int ax,int q){int a=(ax+1)%3,b=(ax+2)%3;while(q--){int t=c[a];c[a]=-c[b];c[b]=t;}return c;}
struct W{P l,h,m;int len;};
template<class Fn>void par_for(u64 n,u64 st,Fn f){atomic<u64> i{0};vector<thread> t;for(int k=0;k<TH;k++)t.emplace_back([&,k]{for(;;){u64 b=i.fetch_add(st);if(b>=n)break;f(k,b,min(n,b+st));}});for(auto&x:t)x.join();}
static vector<u8> rd(string f){vector<u8> d(N);FILE*h=fopen(f.c_str(),"rb");if(!h||fread(d.data(),1,N,h)!=(size_t)N)exit(puts("read"));fclose(h);return d;}
int main(int c,char**v){string dir=v[1];const int T=atoi(v[2]);
  // cubies of the 5x5x5 edges: wings (2,2,1)-type; the two wings of an edge and its middle piece, taken from coordinates
  vector<C> w;for(int x=-2;x<3;x++)for(int y=-2;y<3;y++)for(int z=-2;z<3;z++){C k{x,y,z},s{abs(x),abs(y),abs(z)};sort(s.begin(),s.end());if(s==C{1,2,2})w.push_back(k);}
  struct T0{int ax,side,q,deep;};vector<T0> ts;for(int ax=0;ax<3;ax++)for(int s:{1,-1})for(int q=1;q<4;q++)for(int d=2;d>0;d--)if(q==2||(d==2&&ax<2))ts.push_back({ax,s,q,d});
  auto ix=[&](C k){return int(find(w.begin(),w.end(),k)-w.begin());};auto app=[&](const T0&t,C k){return k[t.ax]*t.side>=t.deep?turn(k,t.ax,t.q):k;};auto mid=[](C k){for(int&x:k)if(abs(x)==1)x=0;return k;};auto oth=[](C k){for(int&x:k)if(abs(x)==1)x=-x;return k;};
  // a middle piece is followed by the frame wing: the wing slot that would travel rigidly with it
  auto mframe=[&](const T0&t,C k){return mid(k)[t.ax]*t.side>=t.deep?turn(k,t.ax,t.q):k;};
  vector<int> set(24,0);vector<int> q{0};set[0]=1;while(q.size()){int a=q.back();q.pop_back();for(auto&t:ts)for(int b:{ix(app(t,w[a])),ix(mframe(t,w[a]))})if(!set[b])set[b]=1,q.push_back(b);}
  if(accumulate(set.begin(),set.end(),0)!=12)exit(puts("orbit"));vector<int> lo,id(24);for(int i=0;i<24;i++)if(set[i]){id[i]=lo.size();lo.push_back(i);}for(int i=0;i<24;i++)if(set[i]){int o=ix(oth(w[i]));if(set[o])exit(puts("pair"));id[o]=id[i];}
  for(auto&t:ts){array<u8,16> l,h,m;for(int i=0;i<16;i++)l[i]=h[i]=m[i]=i;for(int e=0;e<12;e++){C k=w[lo[e]];l[e]=id[ix(app(t,k))];h[e]=id[ix(app(t,oth(k)))];m[e]=id[ix(mframe(t,k))];}M x{pk(l),pk(h),pk(m)};x.li=iv(x.l);x.mi=iv(x.m);x.sg=par(x.l)^par(x.m);x.outer=t.deep==2;x.ax=t.ax;x.side=t.side;mv.push_back(x);if(par(x.l)!=par(x.h))exit(puts("parity"));}
  printf("turns %zu\n",mv.size());const P E=un(0);for(int i=0;i<1000;i++){u32 r=(u32)i*478999u;if(rk(un(r))!=r)exit(puts("rank"));}
  auto xi=[&](P X,int s){return (rk(X)&~1u)|s;};auto xu=[&](u32 r){P a=un(r&~1u);return par(a)?un(r|1):a;};
  auto d4=rd(dir+"/t4s.bin"),d5=rd(dir+"/t5.bin"),cv=rd(dir+"/cov4.bin");const int NM=mv.size();
  struct S{P s,si;bool sw;};vector<S> sy;for(int b=0;b<16;b++){array<u8,16> a;iota(a.begin(),a.end(),0);int sw=-1;for(int e=0;e<12;e++){C k=w[lo[e]];if(b&1)k[0]=-k[0];if(b&2)k[1]=-k[1];if(b&4)k[2]=-k[2];if(b&8)swap(k[0],k[1]);int i=ix(k),q=!set[i];if(sw<0)sw=q;if(q!=sw)exit(puts("mixed"));a[e]=id[i];}sy.push_back({pk(a),iv(pk(a)),sw==1});}
  auto img=[&](P x,int k){P z=mul(mul(sy[k].s,x),sy[k].si);return sy[k].sw?iv(z):z;};
  auto cls=[&](P x,int s,int*kk=0){u32 b=~0u;for(int k=0;k<16;k++){u32 q=xi(img(x,k),s);if(q<b){b=q;if(kk)*kk=k;}}return b;};
  auto step=[&](const M&m,P x){return mul(mul(m.h,x),m.li);};
  auto isrep=[&](u32 r){P x=xu(r);for(int k=1;k<16;k++)if(xi(img(x,k),r&1)<r)return false;return true;};
  if(string(v[3])=="check"){atomic<u64> out{0},bad{0},notrep{0},low{0};vector<int> hf;for(int j=0;j<NM;j++)if(mv[j].ax==2&&mv[j].outer)hf.push_back(j);if(hf.size()!=2)exit(puts("half turns"));
    par_for(N,1<<14,[&](int,u64 b,u64 e){for(u64 r=b;r<e;r++)if(cv[r]){out++;if(d4[r]<10)low++;if(!isrep(r)){notrep++;continue;}P x=xu(r);for(int j:hf)if(cv[cls(step(mv[j],x),(r&1)^mv[j].sg)])bad++;}});
    printf("cover: left out %llu classes, not smallest of class %llu, nearer than 10: %llu, both ends left out %llu\n",(unsigned long long)out,(unsigned long long)notrep,(unsigned long long)low,(unsigned long long)bad);return bad||notrep||low;}
  const int DX=atoi(v[3]),K=atoi(v[4]);int pi=0,pn=1;sscanf(v[5],"%d/%d",&pi,&pn);const size_t maxtop=c>6?atoll(v[6]):~0ull;const auto t0=chrono::steady_clock::now();auto sec=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  auto hs=[](u64 z){z=(z+0x632be59bd9b4e019ull)*0xe9846af9b1a615dull;z^=z>>32;z*=0xe9846af9b1a615dull;return z^z>>28;};
  // way down: from distance e to e-1 to the neighbour whose class has the smallest hash, so that many X share their way
  auto down=[&](P&x,int&s){int e=d4[xi(x,s)];u64 bh=~0ull;P bx=x;int bs=0;for(auto&m:mv){P y=step(m,x);int t=s^m.sg;if(d4[xi(y,t)]!=e-1)continue;u64 h=hs(cls(y,t));if(h<bh)bh=h,bx=y,bs=t;}if(bh==~0ull)exit(puts("way down"));x=bx;s=bs;};
  typedef array<u32,14> Ch;vector<Ch> leaf;atomic<u64> kept{0};{vector<vector<Ch>> p(TH);par_for(N,1<<14,[&](int k,u64 b,u64 e){for(u64 r=b;r<e;r++){if(d4[r]!=DX||cv[r]||!isrep(r))continue;kept++;P x=xu(r);int s=r&1;while(d4[xi(x,s)]>K)down(x,s);int q=0;u32 t=cls(x,s,&q);if(hs(t+17ull)%pn!=(u64)pi)continue;
      x=img(xu(r),q);s=r&1;Ch h{};for(;;){int d=d4[xi(x,s)];h[d]=xi(x,s);if(d<=K)break;down(x,s);}p[k].push_back(h);}});for(auto&a:p)leaf.insert(leaf.end(),a.begin(),a.end());}
  sort(leaf.begin(),leaf.end(),[&](const Ch&a,const Ch&b){for(int d=K;d<=DX;d++)if(a[d]!=b[d])return a[d]<b[d];return false;});vector<array<size_t,2>> top;for(size_t i=0;i<leaf.size();i++)if(!i||leaf[i][K]!=leaf[i-1][K])top.push_back({i,i+1});else top.back()[1]=i+1;
  printf("T %d distance %d: kept X %llu, here %zu, tops %zu, %.0fs\n",T,DX,(unsigned long long)kept,leaf.size(),top.size(),sec());for(int d=K;d<=DX;d++){size_t n=0;for(size_t i=0;i<leaf.size();i++){bool f=!i;for(int e=K;e<=d&&!f;e++)f=leaf[i][e]!=leaf[i-1][e];n+=f;}printf(" at %d: %zu",d,n);}puts("");fflush(stdout);shuffle(top.begin(),top.end(),mt19937(8));if(top.size()>maxtop)top.resize(maxtop);
  // D packed in 48 bits; bit maps of "t5 above lim" for each sign
  auto pack=[](P p){return _pext_u64(_mm_extract_epi64(p,0),0x0f0f0f0f0f0f0f0full)|_pext_u64(_mm_extract_epi64(p,1),0x0f0f0f0full)<<32;};auto unpack=[](u64 z){return _mm_set_epi64x(_pdep_u64(z>>32,0x0f0f0f0full)|0x0f0e0d0c00000000ull,_pdep_u64(z&0xffffffffu,0x0f0f0f0f0f0f0f0full));};
  double share[2][40];vector<vector<u64>> bm(80);{vector<u8> odd(N/2);par_for(N/2,1<<16,[&](int,u64 b,u64 e){for(u64 r=b;r<e;r++)odd[r]=par(un(2*r));});par_for(80,1,[&](int,u64 q,u64){int s=q/40,lim=q%40;if(lim>19){share[s][lim]=1;return;}auto&b=bm[q];b.assign(N/128+2,0);if(lim==19){share[s][lim]=1;return;}/* nothing is above 18 (largest entry of t5.bin is 18) */u64 n=0;for(u32 r=0;r<(u32)N/2;r++)if(d5[2*r+(odd[r]!=s)]>lim)b[r>>6]|=1ull<<(r&63),n++;share[s][lim]=1-n/(N/2.0);});}
  // eight rows of 12 counts at a time: rank digit i = value minus the number of smaller values before it
  auto rank4=[](__m512i p,u32*o){__m512i cnt=p;for(int k=1;k<12;k++){}
    auto sub=[&](__m512i sh,u64 mk){cnt=_mm512_mask_sub_epi8(cnt,_mm512_mask_cmplt_epu8_mask(mk,sh,p),cnt,_mm512_set1_epi8(1));};
    #define SH(k) sub(_mm512_bslli_epi128(p,k),((0xfffull<<k&0xfff)*0x0001000100010001ull));
    SH(1)SH(2)SH(3)SH(4)SH(5)SH(6)SH(7)SH(8)SH(9)SH(10)SH(11)
    const __m512i a=_mm512_broadcast_i32x4(_mm_setr_epi8(11,1,9,1,7,1,5,1,3,1,1,0,0,0,0,0)),b=_mm512_broadcast_i32x4(_mm_setr_epi16(90,1,30,1,2,1,0,0));
    __m512i t=_mm512_madd_epi16(_mm512_maddubs_epi16(cnt,a),b);alignas(64) u32 z[16];_mm512_store_si512(z,t);for(int i=0;i<4;i++)o[i]=z[4*i]*40320u+z[4*i+1]*24u+z[4*i+2];};
  {mt19937 g(3);for(int i=0;i<200000;i++){u32 r[4],o[4];array<u64,8> z;for(int k=0;k<4;k++){r[k]=g()%N;P q=un(r[k]);if(rk(unpack(pack(q)))!=r[k])exit(puts("pack"));memcpy(&z[2*k],&q,16);}rank4(_mm512_loadu_si512(z.data()),o);for(int k=0;k<4;k++)if(o[k]!=r[k])exit(puts("rank4"));}}
  struct Wd{P l,mi;int len,fs;};atomic<u64> rows{0},nword{0},open{0},done{0},nodes{0};mutex om;vector<array<u32,2>> left;
  // remove from L every D (frame of the top) that the word finishes in time
  auto hit=[&](const u64*L,size_t n,P l,P mi,const vector<u64>&b,u8*o){__m512i l4=_mm512_broadcast_i32x4(l),m4=_mm512_broadcast_i32x4(mi);u32 q[64];for(size_t i=0;i<n;i+=64){int e=min<size_t>(64,n-i);for(int k=0;k<e;k+=4){__m512i x=_mm512_castsi128_si512(unpack(L[i+k]));for(int y=1;y<4;y++){P u=unpack(L[min(i+k+y,n-1)]);x=y==1?_mm512_inserti32x4(x,u,1):y==2?_mm512_inserti32x4(x,u,2):_mm512_inserti32x4(x,u,3);}rank4(_mm512_shuffle_epi8(_mm512_shuffle_epi8(l4,x),m4),q+k);for(int y=0;y<4;y++)__builtin_prefetch(&b[q[k+y]>>7]);}for(int k=0;k<e;k++)o[i+k]=!(b[q[k]>>7]>>(q[k]>>1&63)&1);}};
  auto cut=[&](vector<u64>&L,P l,P mi,const vector<u64>&b){u8 o[1024];size_t z=0,n=L.size();for(size_t i=0;i<n;i+=1024){size_t e=min<size_t>(1024,n-i);hit(&L[i],e,l,mi,b,o);for(size_t k=0;k<e;k++){L[z]=L[i+k];z+=!o[k];}}rows+=n;L.resize(z);};
  // a random solution of exactly len turns ending at the solved X with sign fs
  auto walk=[&](P x,int s,int len,int fs,mt19937&g,Wd&w){P l=E,m=E;for(int r=len;r>0;r--){int o=g()%NM,cnt=0,pick=-1;for(int q=0;q<NM;q++){int j=(o+q)%NM;P y=step(mv[j],x);if(d4[xi(y,s^mv[j].sg^fs)]<=r-1&&g()%++cnt==0)pick=j;}if(pick<0)return false;auto&a=mv[pick];x=step(a,x);s^=a.sg;l=mul(a.l,l);m=mul(a.m,m);}if(rk(x)!=0||s!=fs)return false;w={l,iv(m),len,fs};return true;};
  struct Src{P x;int s,TA;vector<array<int,2>> cl;size_t ci;unordered_set<u64> seen;};auto src=[&](P x,int s,int TA){Src a{x,s,TA,{},0,{}};vector<pair<double,array<int,2>>> o;for(int fs=0;fs<2;fs++){int b=d4[xi(x,s^fs)];for(int q=b;q<=b+4&&q<=TA;q++)if(share[fs][min(19,TA-q)]>0)o.push_back({-share[fs][min(19,TA-q)],{q,fs}});}sort(o.begin(),o.end());for(auto&y:o)a.cl.push_back(y.second);return a;};
  auto pool=[&](Src&a,size_t n,mt19937&g,vector<Wd>&o){o.clear();while(a.ci<a.cl.size()&&o.size()<n){int miss=0;while(o.size()<n&&miss<40){Wd w;if(!walk(a.x,a.s,a.cl[a.ci][0],a.cl[a.ci][1],g,w)||!a.seen.insert(hs(pack(w.l))^hs(pack(w.mi)*3+1)).second){miss++;continue;}miss=0;o.push_back(w);}if(miss>=40)a.ci++;}nword+=o.size();};
  // choose words one after another by what they still remove from a sample; returns the chosen order
  auto choose=[&](vector<Wd>&W0,const vector<u64>&smp,int TA,P fl,P fmi,double stop){size_t n=smp.size();vector<vector<u8>> h(W0.size(),vector<u8>(n));for(size_t i=0;i<W0.size();i++){auto&a=W0[i];hit(smp.data(),n,mul(a.l,fl),mul(fmi,a.mi),bm[a.fs*40+min(19,TA-a.len)],h[i].data());}
    vector<vector<u64>> b(W0.size(),vector<u64>(n/64+1,0));for(size_t i=0;i<b.size();i++)for(size_t k=0;k<n;k++)b[i][k>>6]|=(u64)h[i][k]<<(k&63);vector<u64> rest(n/64+1,0);for(size_t k=0;k<n;k++)rest[k>>6]|=1ull<<(k&63);size_t r=n;vector<Wd> o;while(r){size_t bg=0,bi=0;for(size_t i=0;i<b.size();i++){size_t q=0;for(size_t k=0;k<rest.size();k++)q+=__builtin_popcountll(b[i][k]&rest[k]);if(q>bg)bg=q,bi=i;}if(!bg||bg<stop*r)break;o.push_back(W0[bi]);for(size_t k=0;k<rest.size();k++)rest[k]&=~b[bi][k];r-=bg;}return o;};
  const double pl=max(1e-4,share[0][max(0,min(19,T-DX))]);
  // node at distance d with leaves [a,b): L = open D in the frame of the top; D here = fl D fm^-1 going up, kept as (l, m^-1) from top frame to node frame
  function<void(int,size_t,size_t,P,P,vector<u64>&,mt19937&)> visit=[&](int d,size_t a,size_t b,P fl,P fmi,vector<u64>&L,mt19937&g){nodes++;const u32 r=leaf[a][d];const int TA=T-(DX-d);vector<array<size_t,2>> ch;if(d<DX)for(size_t i=a;i<b;i++)if(i==a||leaf[i][d+1]!=leaf[i-1][d+1])ch.push_back({i,i+1});else ch.back()[1]=i+1;
    if(L.size()&&!(d<DX&&ch.size()==1)&&d>K){Src S1=src(xu(r),r&1,TA);vector<Wd> W0;int dry=0;for(int rd=0;L.size();rd++){size_t n=L.size();if(d==DX&&rd>400)break;pool(S1,n>1000000?768:n>100000?256:n>5000?96:48,g,W0);if(W0.empty()){if(d==DX&&++dry<4){S1.ci=0;continue;}break;}const u64 c0=n;u64 cost=0;
        if(n>500){vector<u64> sm(min<size_t>(n,n>100000?2048:512));for(auto&x:sm)x=L[g()%n];W0=choose(W0,sm,TA,fl,fmi,d==DX?0.01:0.03);}
        for(auto&w:W0){cost+=L.size();cut(L,mul(w.l,fl),mul(fmi,w.mi),bm[w.fs*40+min(19,TA-w.len)]);if(L.empty())break;}
        if(d<DX&&(c0-L.size())*(double)ch.size()/pl<=cost*0.7)break;}}
    if(L.empty()){done+=b-a;return;}
    if(d==DX){open+=L.size();done++;lock_guard<mutex> lk(om);for(u64 z:L)left.push_back({r,rk(mul(mul(fl,unpack(z)),fmi))});return;}
    for(auto&q:ch){u32 y=leaf[q[0]][d+1];P z=xu(y);int j=-1;for(int i=0;i<NM;i++)if(xi(step(mv[i],z),(y&1)^mv[i].sg)==r)j=i;if(j<0)exit(puts("child"));/* child z goes to x by turn j: D_x = l D_z m^-1, so D_z = l^-1 D_x m */if(q[1]==b)visit(d+1,q[0],q[1],mul(mv[j].li,fl),mul(fmi,mv[j].m),L,g);else{vector<u64> c=L;visit(d+1,q[0],q[1],mul(mv[j].li,fl),mul(fmi,mv[j].m),c,g);}}};
  u64 total=0;size_t tn=0;for(auto&tp:top){total+=tp[1]-tp[0];const u32 r=leaf[tp[0]][K];const int TA=T-(DX-K);mt19937 g(r+1);Src S1=src(xu(r),r&1,TA);vector<Wd> W0;pool(S1,1500,g,W0);if(W0.empty())exit(puts("no word"));
    // all D of the sign of this top, less those done by the first word, then the chosen words
    const int sg=r&1;auto geto=[&](u64 q){P D=un(2*q);return par(D)==sg?D:un(2*q+1);};vector<u64> sm(8192);for(auto&z:sm)z=pack(geto(g()%(N/2)));vector<Wd> o=choose(W0,sm,TA,E,E,0.02);if(o.empty())exit(puts("no choice"));
    const Wd f=o[0];P fli=iv(f.l),fm=iv(f.mi);auto&fb=bm[f.fs*40+min(19,TA-f.len)];vector<vector<u64>> p(TH);
    par_for(N/2,1<<18,[&](int k,u64 b,u64 e){vector<u64> z;for(u64 q=b;q<e;q++)if(fb[q>>6]>>(q&63)&1){P D=un(2*q);if(par(D)!=f.fs)D=un(2*q+1);z.push_back(pack(mul(mul(fli,D),fm)));}for(size_t i=1;i<o.size()&&z.size();i++)cut(z,o[i].l,o[i].mi,bm[o[i].fs*40+min(19,TA-o[i].len)]);p[k].insert(p[k].end(),z.begin(),z.end());});
    vector<u64> L;for(auto&a:p)L.insert(L.end(),a.begin(),a.end()),vector<u64>().swap(a);const size_t l0=L.size();
    // hand the branches at distance K+1 (and, for balance, K+2) to the threads
    if(L.empty()){done+=tp[1]-tp[0];}else{vector<array<size_t,2>> ch;for(size_t i=tp[0];i<tp[1];i++)if(i==tp[0]||leaf[i][K+1]!=leaf[i-1][K+1])ch.push_back({i,i+1});else ch.back()[1]=i+1;par_for(ch.size(),1,[&](int,u64 i,u64){mt19937 g2(r+7*i+5);u32 y=leaf[ch[i][0]][K+1];P z=xu(y);int j=-1;for(int q=0;q<NM;q++)if(xi(step(mv[q],z),(y&1)^mv[q].sg)==r)j=q;if(j<0)exit(puts("child"));vector<u64> c=L;visit(K+1,ch[i][0],ch[i][1],mv[j].li,mv[j].m,c,g2);});}
    fprintf(stderr,"%zu/%zu tops, X %llu, open %llu, list %zu after %zu words, nodes %llu, words %llu, rows %.3g, %.0fs\n",++tn,top.size(),(unsigned long long)done,(unsigned long long)open,l0,o.size(),(unsigned long long)nodes,(unsigned long long)nword,(double)rows,sec());}
  if(done!=total)exit(puts("count"));for(size_t i=0;i<left.size()&&i<50;i++)printf("open X %u D %u\n",left[i][0],left[i][1]);
  printf("W45 T %d distance %d part %d/%d%s: X %llu, open pairs %llu, words %llu, rows %.4g, %.0fs\n",T,DX,pi,pn,maxtop==~0ull?"":" SAMPLE",(unsigned long long)total,(unsigned long long)open,(unsigned long long)nword,(double)rows,sec());}
