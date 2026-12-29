// Joins stages 2 and 3 of the 5x5x5. For every stage 2 position x a starting orientation c0 of the middle edges is chosen,
// then every placement y of the low wings must be solved within T turns by some word that solves x.
// usage: j23 T slack fraction [part/n] [threads]
#include "s23.h"
#include "s2.h"
int main(int ac,char**av){const int T=atoi(av[1]),SL=atoi(av[2]);double frac=atof(av[3]);int pi=0,pn=1;if(ac>4)sscanf(av[4],"%d/%d",&pi,&pn);const int TH=ac>5?atoi(av[5]):4;S3 s;S2 z;const u32 NY=s.NY;const size_t RB=(NY+1)/2;
  vector<u8> d2(S2::N);{FILE*f=fopen("t2.bin","rb");if(!f||fread(d2.data(),1,S2::N,f)!=S2::N)abort();fclose(f);}
  u8*d3=(u8*)aligned_alloc(1<<21,((2048*RB+64)>>21)+1<<21);{FILE*f=fopen("t3.bin","rb");if(!f||fread(d3,1,2048*RB,f)!=2048*RB)abort();fclose(f);}
  // share of placements over each limit, per orientation
  vector<array<float,17>> lg(2048);vector<array<u32,17>> over(2048);int m3=0;{atomic<int> ci{0};vector<thread> th;mutex mu;for(int t=0;t<TH;t++)th.emplace_back([&]{for(;;){int c=ci++;if(c>=2048)break;u32 h[16]={0};const u8*r=d3+c*RB;for(u32 y=0;y<NY;y++)h[r[y/2]>>(y%2*4)&15]++;u32 o=0;int mx=0;for(int i=15;i>=0;i--){over[c][i]=o;lg[c][i]=o?logf(o/(float)NY):-1000;o+=h[i];if(h[i])mx=max(mx,i);}over[c][16]=0;lg[c][16]=-1000;lock_guard<mutex> l(mu);m3=max(m3,mx);}});for(auto&x:th)x.join();}
  vector<vector<float>> lgt(17,vector<float>(2048));for(int c=0;c<2048;c++)for(int l=0;l<17;l++)lgt[l][c]=lg[c][l];
  u64 h2[32]={0};for(u8 x:d2)h2[min<int>(x,31)]++;int m2=0;for(int i=0;i<31;i++)if(h2[i])m2=i;printf("stage maxima %d and %d (any orientation), target %d; best orientation, placements over limit:",m2,m3,T);for(int l=8;l<m3;l++){u32 b=~0u;for(auto&o:over)b=min(b,o[l]);printf(" %d:%u",l,b);}puts("");
  int bestmax=m3;for(int l=m3;l>=0;l--){bool z0=false;for(auto&o:over)z0|=o[l]==0;if(z0)bestmax=l;}
  vector<vector<u32>> Xs(TH);{atomic<u32> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{for(;;){u32 b=ni.fetch_add(1<<16);if(b>=S2::N)break;for(u32 x=b;x<min(S2::N,b+(1u<<16));x++)if(d2[x]+bestmax>T){bool c=true;for(int k=1;k<16&&c;k++){u32 y=z.sym(x,k);if(d2[y]!=d2[x])abort();c=y>=x;}if(c)Xs[t].push_back(x);}}});for(auto&x:th)x.join();}
  vector<u32> X;for(auto&p:Xs)X.insert(X.end(),p.begin(),p.end());sort(X.begin(),X.end());mt19937 g0(3);shuffle(X.begin(),X.end(),g0);if(frac<1)X.resize(max<size_t>(1,X.size()*frac));if(pn>1){vector<u32> y;for(size_t i=pi;i<X.size();i+=pn)y.push_back(X[i]);X.swap(y);}
  const int WANT=getenv("WANT")?atoi(getenv("WANT")):1;const int TRY=getenv("TRY")?atoi(getenv("TRY")):1;if(getenv("LIST")){set<u32> q;ifstream in(getenv("LIST"));u32 v;while(in>>v)q.insert(v);X.assign(q.begin(),q.end());}
  map<int,int> hx;for(u32 x:X)hx[d2[x]]++;printf("best single orientation has maximum %d; positions to do %zu:",bestmax,X.size());for(auto&[d,c]:hx)printf(" %d:%d",d,c);puts("");fflush(stdout);
  const int NM=Q.mv.size();typedef array<u8,24> P24;atomic<size_t> xi{0};atomic<u64> open{0},words{0},lst{0};vector<array<u32,3>> left;mutex mu;auto t0=chrono::steady_clock::now();vector<thread> th;
  for(int t=0;t<TH;t++)th.emplace_back([&,t]{mt19937 g(t+100*pi+7);vector<u32> A(NY+64);vector<u32> T1(4096),T2(4096);struct W{P24 w,m;int len;};
    for(;;){size_t i=xi++;if(i>=X.size())break;const u32 x=X[i];const int d=d2[x];vector<W> ws;size_t want=0;
      function<void(u32,const P24&,const P24&,int,int)> dfs=[&](u32 p,const P24&w,const P24&m,int used,int lim){if(used==lim){if(p==z.goal)ws.push_back({w,m,used});return;}int o[32];for(int j=0;j<NM;j++)o[j]=j;for(int j=NM-1;j>0;j--)swap(o[j],o[g()%(j+1)]);
        for(int q=0;q<NM&&ws.size()<want;q++){int j=o[q];u32 y=z.go(p,j);if(used+1+d2[y]>lim)continue;P24 a,b;for(int e=0;e<24;e++)a[e]=s.wp[j][w[e]],b[e]=s.mp[j][m[e]];dfs(y,a,b,used+1,lim);if(used>0&&g()%3==0)return;}};
      P24 id;iota(id.begin(),id.end(),0);int c0=-1;size_t n=0;u64 nw=0;for(int att=0;att<TRY;att++){c0=-1;n=0;bool started=false;
      for(int round=0;round<60;round++){ws.clear();int sl=round==0?(att?g()%(SL+1):0):min(SL,round<4?0:round<12?1:round%(SL+1));want=(round?64:T-d>=12?10:24)*WANT;dfs(x,id,id,0,d+sl);if(ws.empty())continue;
        if(c0<0){vector<float> v(2048,0.f);u16 to[2048];for(auto&w:ws){to[0]=S3::cmove(0,w.m);u16 bs[11];for(int k=0;k<11;k++)bs[k]=S3::cmove(1<<k,w.m)^to[0];const float*lt=lgt[min(16,T-w.len)].data();v[0]+=lt[to[0]];for(int c=1;c<2048;c++){to[c]=to[c&(c-1)]^bs[__builtin_ctz(c)];v[c]+=lt[to[c]];}}c0=min_element(v.begin(),v.end())-v.begin();}
        vector<pair<float,int>> od;for(size_t k=0;k<ws.size();k++)od.push_back({lg[S3::cmove(c0,ws[k].m)][min(16,T-ws[k].len)],k});sort(od.begin(),od.end());
        bool fin=false;for(auto&[v,k]:od){auto&w=ws[k];int lim=T-w.len,c=S3::cmove(c0,w.m);const u8*r=d3+c*RB;nw++;if(over[c][min(16,lim)]==0){n=0;started=true;fin=true;break;}
          if(!started){started=true;P24 iv;for(int e=0;e<24;e++)iv[w.w[e]]=e;T1[0]=T2[0]=0;for(int q=1;q<4096;q++){int b=__builtin_ctz(q);T1[q]=T1[q&(q-1)]|1u<<iv[b];T2[q]=T2[q&(q-1)]|1u<<iv[b+12];}
            const __m512i L=_mm512_set1_epi8(lim),m4=_mm512_set1_epi8(15);n=0;for(size_t q=0;q<RB;q+=64){__m512i v5=_mm512_loadu_si512(r+q);u64 lo=_mm512_cmpgt_epu8_mask(_mm512_and_si512(v5,m4),L),hi=_mm512_cmpgt_epu8_mask(_mm512_and_si512(_mm512_srli_epi16(v5,4),m4),L);while(lo){u32 y=(q+__builtin_ctzll(lo))*2;lo&=lo-1;if(y<NY){u32 k2=s.un[y];A[n++]=T1[k2&4095]|T2[k2>>12];}}while(hi){u32 y=(q+__builtin_ctzll(hi))*2+1;hi&=hi-1;if(y<NY){u32 k2=s.un[y];A[n++]=T1[k2&4095]|T2[k2>>12];}}}
            lst+=n;}
          else{T1[0]=T2[0]=0;for(int q=1;q<4096;q++){int b=__builtin_ctz(q);T1[q]=T1[q&(q-1)]|1u<<w.w[b];T2[q]=T2[q&(q-1)]|1u<<w.w[b+12];}
            size_t m=0;const __m512i lo12=_mm512_set1_epi32(4095),L=_mm512_set1_epi32(lim),f=_mm512_set1_epi32(15),k16=_mm512_set1_epi32(65535);
            for(size_t q=0;q<n;q+=16){__mmask16 mk=n-q>=16?0xffff:(1u<<(n-q))-1;__m512i a=_mm512_loadu_si512(&A[q]);__m512i b=_mm512_or_si512(_mm512_i32gather_epi32(_mm512_and_si512(a,lo12),T1.data(),4),_mm512_i32gather_epi32(_mm512_and_si512(_mm512_srli_epi32(a,12),lo12),T2.data(),4));
              __m512i rr=_mm512_add_epi32(_mm512_i32gather_epi32(_mm512_srli_epi32(b,12),s.off,4),_mm512_and_si512(_mm512_i32gather_epi32(_mm512_and_si512(b,lo12),s.rk12,2),k16));
              __m512i n4=_mm512_i32gather_epi32(_mm512_srli_epi32(rr,1),r,1);n4=_mm512_and_si512(_mm512_srlv_epi32(n4,_mm512_slli_epi32(_mm512_and_si512(rr,_mm512_set1_epi32(1)),2)),f);
              mk=_mm512_mask_cmpgt_epi32_mask(mk,n4,L);_mm512_mask_compressstoreu_epi32(&A[m],mk,a);m+=__builtin_popcount(mk);}
            n=m;}
          if(!n){fin=true;break;}}
        if(fin)break;}
      if(started&&!n)break;}
      words+=nw;if(n){open+=n;lock_guard<mutex> l(mu);for(size_t q=0;q<n;q++)left.push_back({x,(u32)c0,A[q]});}
      if(i%max<size_t>(1,X.size()/20)==0){fprintf(stderr,"  %zu/%zu open %llu words %llu first lists %llu %.0fs\n",i,X.size(),(unsigned long long)open.load(),(unsigned long long)words.load(),(unsigned long long)lst.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());}}});
  for(auto&x:th)x.join();printf("T %d part %d/%d: open %llu in %zu positions, words %llu, %.0fs\n",T,pi,pn,(unsigned long long)open.load(),X.size(),(unsigned long long)words.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());
  if(getenv("LIST")){set<u32> o;for(auto&l:left)o.insert(l[0]);printf("positions still open %zu:",o.size());for(u32 x:o)printf(" %u",x);puts("");return 0;}
  if(frac>=1){string fn="res/j23."+to_string(T)+"."+to_string(pi)+"-"+to_string(pn);FILE*f=fopen(fn.c_str(),"wb");fwrite(left.data(),12,left.size(),f);fclose(f);}}
