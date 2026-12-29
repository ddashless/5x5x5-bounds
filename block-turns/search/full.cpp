// Complete search of all 4900^3 centre configurations (three axes at once, edges stay paired), up to 16 symmetries.
// One 70x70 bit table per position of axes 0,1. A bit is set only if that position is solvable within L moves.
// usage: full macros shortlen longlen u : words up to shortlen for every row, up to longlen for rows with at most u open positions
#include "c5.h"
#include <immintrin.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
static Cube Q;typedef array<u8,48> P48;typedef array<u8,70> P70;
int main(int ac,char**av){int sl=atoi(av[2]),maxl=atoi(av[3]),U=atoi(av[4]),T=ac>5?atoi(av[5]):4,LX=ac>6?atoi(av[6]):99;
  vector<pair<P48,u8>> mac;{FILE*f=fopen(av[1],"rb");P48 c;u8 l;while(fread(c.data(),1,48,f)==48&&fread(&l,1,1,f)==1)mac.push_back({c,l});fclose(f);}
  vector<P48> out;for(auto&m:Q.mv)if(!m.wide){P48 c;copy(m.C,m.C+48,c.begin());out.push_back(c);}
  auto mul=[](const P48&a,const P48&b){P48 r;for(int i=0;i<48;i++)r[i]=b[a[i]];return r;};
  map<P48,u8> best;for(auto&[c,l]:mac)best[c]=l;for(auto&o:out)best[o]=1;P48 id;iota(id.begin(),id.end(),0);best.erase(id);
  vector<pair<P48,u8>> prim;for(auto&[c,l]:best){if(l>maxl)continue;bool dom=false;if(l>1)for(auto&o:out){auto a=best.find(mul(o,c));if(a!=best.end()&&a->second+1<=l){dom=true;break;}a=best.find(mul(c,o));if(a!=best.end()&&a->second+1<=l){dom=true;break;}}if(!dom)prim.push_back({c,l});}
  int id70[256],un[70],z=0;for(int m=0;m<256;m++)if(__builtin_popcount(m)==4)un[z]=m,id70[m]=z++;
  auto half=[&](const P48&c,int ax,int o){P70 r;for(int a=0;a<70;a++){int t=0;for(int i=0;i<8;i++)if(un[a]>>i&1)t|=1<<(c[16*ax+o+i]-16*ax-o);r[a]=id70[t];}return r;};
  struct A{array<P70,6> p;u8 l;};map<array<P70,6>,int> uni;for(auto&[c,l]:prim){array<P70,6> k;for(int i=0;i<6;i++)k[i]=half(c,i/2,i%2*8);auto it=uni.emplace(k,l).first;it->second=min<int>(it->second,l);}
  vector<A> act;for(auto&[k,l]:uni)act.push_back({k,(u8)l});stable_sort(act.begin(),act.end(),[](const A&a,const A&b){return a.l<b.l;});
  const int NA=act.size();int NS=0;while(NS<NA&&act[NS].l<=sl)NS++;
  // symmetries fixing the third axis: maps of the 48 centres, + face to - face swaps colours
  struct Sy{bool sw;P70 p[6];};vector<Sy> sy;
  for(int sw=0;sw<2;sw++)for(int b=0;b<8;b++){Sy y;y.sw=sw;int m[48];for(int i=0;i<48;i++){V v=Q.cen[i];V u;u[sw?1:0]=v[0]*(b&1?-1:1);u[sw?0:1]=v[1]*(b&2?-1:1);u[2]=v[2]*(b&4?-1:1);m[i]=Q.ci.at(u);}
    for(int h=0;h<6;h++){int ax=h/2,base=ax*16+h%2*8;int tb=m[base]/8*8;bool fl=m[base]%8>=4;for(int a=0;a<70;a++){int t=0;for(int i=0;i<8;i++){if(m[base+i]/8*8!=tb)abort();if(un[a]>>i&1)t|=1<<(m[base+i]-tb);}if(fl)t^=255;y.p[h][a]=id70[t];}if(tb/8!=(ax<2&&sw?(1-ax)*2+h%2:h))abort();}
    sy.push_back(y);}
  // check: conjugating any action by any symmetry gives an action of the same length
  for(auto&y:sy)for(auto&[k,l]:uni)if(l<=6){array<P70,6> r;for(int h=0;h<6;h++){int t=h/2<2&&y.sw?(1-h/2)*2+h%2:h;for(int a=0;a<70;a++)r[t][y.p[h][a]]=y.p[h][k[h][a]];}auto it=uni.find(r);if(it==uni.end()||it->second!=l)abort();}
  printf("actions %d (short %d), symmetry check passed\n",NA,NS);fflush(stdout);
  const u32 N=4900*4900;vector<u32> rep(N,~0u);vector<u8> rk(N);vector<u32> X;
  auto sx=[&](const Sy&y,u32 x){int c[4]={int(x/343000),int(x/4900%70),int(x%4900/70),int(x%70)};int d[4];for(int h=0;h<4;h++)d[y.sw?(h+2)%4:h]=y.p[h][c[h]];return ((d[0]*70u+d[1])*70+d[2])*70+d[3];};
  vector<int> inv(16);for(int k=0;k<16;k++)for(int j=0;j<16;j++){bool ok=true;for(u32 x=1;x<N&&ok;x+=999983)ok=sx(sy[j],sx(sy[k],x))==x;for(int h=4;h<6;h++)for(int a=0;a<70;a++)ok&=sy[j].p[h][sy[k].p[h][a]]==a;if(ok)inv[k]=j;}
  for(u32 x=0;x<N;x++)if(rep[x]==~0u){for(int k=0;k<16;k++){u32 y=sx(sy[k],x);if(rep[y]==~0u){rep[y]=X.size();rk[y]=inv[k];}}X.push_back(x);}
  for(u32 x=0;x<N;x+=97)if(sx(sy[rk[x]],x)!=X[rep[x]])abort();

  if(getenv("IMPR")){// improve the saved table: positions with bound >= top are retried with one or two extra words in front
    int top=atoi(getenv("TOP"));const size_t bud=atof(getenv("BUD"));vector<u8> tb4((size_t)X.size()*2450);{FILE*f=fopen(getenv("IMPR"),"rb");if(!f||fread(tb4.data(),1,tb4.size(),f)!=tb4.size())abort();fclose(f);}
    auto get=[&](u32 x,int i,int j){const Sy&y=sy[rk[x]];int q=y.p[4][i]*70+y.p[5][j];return 19+(tb4[(size_t)rep[x]*2450+q/2]>>(q&1?4:0)&15);};
    vector<array<vector<u16>,2>> mv(NA);for(int a=0;a<NA;a++)for(int s=0;s<2;s++){mv[a][s].resize(4900);for(int c=0;c<4900;c++)mv[a][s][c]=act[a].p[2*s][c/70]*70+act[a].p[2*s+1][c%70];}
    vector<int> en(maxl+2,0);for(int l=1;l<=maxl;l++){int e=0;while(e<NA&&act[e].l<=l)e++;en[l]=e;}
    vector<A> lw;if(getenv("LONG")){// words of 9 and 10 turns, tried once in front
      FILE*f=fopen(getenv("LONG"),"rb");P48 c;u8 l;vector<pair<P48,u8>> v;while(fread(c.data(),1,48,f)==48&&fread(&l,1,1,f)==1)if(l>8)v.push_back({c,l});fclose(f);shuffle(v.begin(),v.end(),mt19937(3));for(auto&[c,l]:v){A w;w.l=l;for(int i=0;i<6;i++)w.p[i]=half(c,i/2,i%2*8);lw.push_back(w);}printf("long words %zu\n",lw.size());fflush(stdout);}
    struct St{u32 r;u8 i,j;};vector<St> L0;map<int,u64> h;for(u32 r=0;r<X.size();r++)for(int q=0;q<4900;q++){int v=19+(tb4[(size_t)r*2450+q/2]>>(q&1?4:0)&15);if(v>=top-1)h[v]++;if(v>=top)L0.push_back({r,(u8)(q/70),(u8)(q%70)});}
    for(auto&[v,n]:h)printf("bound %d: %llu positions in the reduced table\n",v,(unsigned long long)n);fflush(stdout);shuffle(L0.begin(),L0.end(),mt19937(1));
    atomic<size_t> xi{0};atomic<u64> h1{0},h2{0},lf{0};vector<thread> th;vector<vector<St>> open(T);const int goal=top-1;auto t0=chrono::steady_clock::now();
    for(int t=0;t<T;t++)th.emplace_back([&,t]{mt19937 g(t);for(;;){size_t z=xi++;if(z>=L0.size())break;St s=L0[z];u32 x=X[s.r];int ok=0;
        auto go=[&](u32 x,int a){return mv[a][0][x/4900]*4900u+mv[a][1][x%4900];};
        for(int a=0;a<NA&&!ok;a++)if(goal-act[a].l>=19&&get(go(x,a),act[a].p[4][s.i],act[a].p[5][s.j])<=goal-act[a].l)ok=1;
        if(!ok&&lw.size()){size_t o=g()%lw.size();for(size_t c=0;c<lw.size()&&!ok;c++){const A&w=lw[(o+c)%lw.size()];int c0=x/343000,c1=x/4900%70,c2=x%4900/70,c3=x%70;u32 y=((w.p[0][c0]*70u+w.p[1][c1])*70+w.p[2][c2])*70+w.p[3][c3];if(goal-w.l>=19&&get(y,w.p[4][s.i],w.p[5][s.j])<=goal-w.l)ok=2;}}
        if(!ok&&lw.size()&&getenv("L2"))for(int a=0;a<en[atoi(getenv("L2"))]&&!ok;a++){u32 y0=go(x,a);int i=act[a].p[4][s.i],j=act[a].p[5][s.j],g2=goal-act[a].l;int c0=y0/343000,c1=y0/4900%70,c2=y0%4900/70,c3=y0%70;for(auto&w:lw){if(g2-w.l<19)continue;u32 y=((w.p[0][c0]*70u+w.p[1][c1])*70+w.p[2][c2])*70+w.p[3][c3];if(get(y,w.p[4][i],w.p[5][j])<=g2-w.l){ok=2;break;}}}
        for(size_t n=0;!ok&&n<bud;){int a=g()%(g()%4?en[min(6,maxl)]:NA);int l=act[a].l;u32 y=go(x,a);int i=act[a].p[4][s.i],j=act[a].p[5][s.j];int m=min(maxl,goal-19-l);if(m<1){n++;continue;}int e=en[m];int o=g()%e,c=min(e,512);for(int k=0;k<c&&!ok;k++){int b=(o+k)%e;n++;if(get(go(y,b),act[b].p[4][i],act[b].p[5][j])<=goal-l-act[b].l)ok=2;}}
        if(ok){(ok==1?h1:h2)++;int q=s.i*70+s.j;u8&w=tb4[(size_t)s.r*2450+q/2];u8 old,nw;do{old=__atomic_load_n(&w,__ATOMIC_RELAXED);nw=q&1?(old&15)|(goal-19)<<4:(old&0xf0)|(goal-19);}while(!__atomic_compare_exchange_n(&w,&old,nw,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED));}
        else{lf++;open[t].push_back(s);}
        if(z%max<size_t>(1,L0.size()/10)==0)fprintf(stderr,"  %zu/%zu one word %llu two words %llu open %llu %.0fs\n",z,L0.size(),(unsigned long long)h1.load(),(unsigned long long)h2.load(),(unsigned long long)lf.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());}});
    for(auto&x:th)x.join();printf("to %d: one word %llu, two words %llu, open %llu, %.0fs\n",goal,(unsigned long long)h1.load(),(unsigned long long)h2.load(),(unsigned long long)lf.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());
    int k=0;for(auto&v:open)for(auto&s:v)if(k++<5)printf("open: r %u i %d j %d\n",s.r,s.i,s.j);
    FILE*f=fopen(getenv("IMPR"),"r+b");fwrite(tb4.data(),1,tb4.size(),f);fclose(f);return 0;}
  const u32 R=X.size();vector<u32> wt(R);for(u32 r:rep)wt[r]++;
  // bit lookups for the third axis: row permutation and byte/bit pattern, per action and symmetry
  struct alignas(64) TB{u8 ix[80],bt[80],row[70];};vector<TB> tb((size_t)NA*16);
  for(int a=0;a<NA;a++)for(int k=0;k<16;k++){TB&t=tb[a*16+k];memset(&t,0,sizeof t);for(int i=0;i<70;i++){t.row[i]=sy[k].p[4][act[a].p[4][i]];int q=sy[k].p[5][act[a].p[5][i]];t.ix[i]=q>>3;t.bt[i]=1<<(q&7);}}
  vector<array<vector<u16>,2>> mv(NA);for(int a=0;a<NA;a++)for(int s=0;s<2;s++){mv[a][s].resize(4900);for(int c=0;c<4900;c++)mv[a][s][c]=act[a].p[2*s][c/70]*70+act[a].p[2*s+1][c%70];}
  const size_t RB=640;const int W=maxl+1;auto al=[&](size_t n){void*p=mmap(0,n,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);if(p==MAP_FAILED)abort();madvise(p,n,MADV_HUGEPAGE);return(u8*)p;};
  vector<u8*> S(W);for(auto&p:S)p=al(R*RB);vector<vector<u16>> cnt(W,vector<u16>(R));
  printf("starting positions %u, %.1f GB\n",R,R*RB*W/1e9);fflush(stdout);
  {int s1=id70[15];u32 s0=((s1*70u+s1)*70+s1)*70+s1;const Sy&y=sy[rk[s0]];int i=y.p[4][s1],j=y.p[5][s1];// every image under the stabiliser is the same solved position
   S[0][rep[s0]*RB+i*9+j/8]|=1<<j%8;cnt[0][rep[s0]]=1;}
  // SAVE=file: 4-bit table of bounds, 0 = at most 19, v = 19+v
  u8*tab=nullptr;if(getenv("SAVE")){int fd=open(getenv("SAVE"),O_RDWR|O_CREAT|O_TRUNC,0644);if(ftruncate(fd,(size_t)R*2450))abort();tab=(u8*)mmap(0,(size_t)R*2450,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);if(tab==MAP_FAILED)abort();}
  // SAVELO=file: the same for low bounds, 0 = at most 5, v = 5+v, only valid where the high table holds 0
  u8*lot=nullptr;if(getenv("SAVELO")){int fd=open(getenv("SAVELO"),O_RDWR|O_CREAT|O_TRUNC,0644);if(ftruncate(fd,(size_t)R*2450))abort();lot=(u8*)mmap(0,(size_t)R*2450,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);if(lot==MAP_FAILED)abort();}
  auto t0=chrono::steady_clock::now();u64 total=(u64)N*4900;int first=1;
  for(int L=1;;L++){int c=L%W,pv=(L-1)%W;atomic<u32> ri{0};atomic<u64> done{0},openr{0};vector<thread> th;
    for(int t=0;t<T;t++)th.emplace_back([&]{alignas(64) u64 acc[70][2];const __m512i one=_mm512_setzero_si512();(void)one;for(;;){u32 b=ri.fetch_add(256);if(b>=R)break;for(u32 r=b;r<min(R,b+256);r++){
        u8*o=S[c]+r*RB,*pr=S[pv]+r*RB;u32 n=cnt[pv][r];if(n==4900){memcpy(o,pr,RB);cnt[c][r]=n;done+=(u64)n*wt[r];continue;}
        for(int i=0;i<70;i++){acc[i][0]=*(u64*)(pr+i*9);acc[i][1]=pr[i*9+8];}
        const u32 x=X[r],xa=x/4900,xb=x%4900;bool full=false;
        auto run=[&](int a0,int a1){struct J{const u8*p;const TB*t;}jb[32];int nj=0;
          auto flush=[&]{for(int q=0;q<nj&&!full;q++){const u8*p=jb[q].p;const TB&t=*jb[q].t;__m512i ix=_mm512_load_si512(t.ix),bt=_mm512_loadu_si512(t.bt);__m128i ix2=_mm_loadu_si128((const __m128i*)(t.ix+64)),bt2=_mm_loadu_si128((const __m128i*)(t.bt+64));
              u64 al1=~0ull,al2=63;for(int i=0;i<70;i++){__m128i w=_mm_loadu_si128((const __m128i*)(p+t.row[i]*9));acc[i][0]|=_mm512_test_epi8_mask(_mm512_shuffle_epi8(_mm512_broadcast_i32x4(w),ix),bt);acc[i][1]|=_mm_test_epi8_mask(_mm_shuffle_epi8(w,ix2),bt2)&63;al1&=acc[i][0];al2&=acc[i][1];}
              if(al1==~0ull&&al2==63)full=true;}nj=0;};
          for(int a=a0;a<a1&&!full;a++){if(act[a].l>L)break;u32 y=mv[a][0][xa]*4900u+mv[a][1][xb],ry=rep[y];int sl=(L-act[a].l)%W;if(!cnt[sl][ry])continue;const u8*p=S[sl]+ry*RB;for(int k=0;k<640;k+=64)__builtin_prefetch(p+k);jb[nj++]={p,&tb[a*16+rk[y]]};if(nj==32)flush();}
          flush();};
        run(0,NS);n=0;for(auto&w:acc)n+=__builtin_popcountll(w[0])+__builtin_popcountll(w[1]);
        if(n<4900&&((int)(4900-n)<=U||L>=LX)&&NA>NS){run(NS,NA);n=0;for(auto&w:acc)n+=__builtin_popcountll(w[0])+__builtin_popcountll(w[1]);}
        if(lot&&L>=5&&L<20)for(int i=0;i<70;i++){u64 ol=0,oh=0;if(L>5){ol=*(u64*)(pr+i*9);oh=pr[i*9+8];}u64 w[2]={acc[i][0]&~ol,acc[i][1]&~oh};for(int h=0;h<2;h++)while(w[h]){int q=i*70+h*64+__builtin_ctzll(w[h]);w[h]&=w[h]-1;lot[(size_t)r*2450+q/2]|=(L-5)<<(q&1?4:0);}}
        if(tab&&L>=19)for(int i=0;i<70;i++){u64 ol=0,oh=0;if(L>19){ol=*(u64*)(pr+i*9);oh=pr[i*9+8];}u64 w[2]={acc[i][0]&~ol,acc[i][1]&~oh};for(int h=0;h<2;h++)while(w[h]){int q=i*70+h*64+__builtin_ctzll(w[h]);w[h]&=w[h]-1;u8&z=tab[(size_t)r*2450+q/2];z=q&1?(z&15)|(L-19)<<4:(z&0xf0)|(L-19);}}
        for(int i=0;i<70;i++){memcpy(o+i*9,&acc[i][0],8);o[i*9+8]=acc[i][1];}cnt[c][r]=n;done+=(u64)n*wt[r];if(n<4900)openr++;}}});
    for(auto&x:th)x.join();
    printf("within %d: %llu of %llu, open %llu in %llu rows  %.0fs\n",L,(unsigned long long)done.load(),(unsigned long long)total,(unsigned long long)(total-done),(unsigned long long)openr.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());fflush(stdout);(void)first;
    if(done==total){printf("RADIUS <= %d\n",L);break;}if(L>45)break;}
  if(tab)msync(tab,(size_t)R*2450,MS_SYNC);if(lot)msync(lot,(size_t)R*2450,MS_SYNC);
}
