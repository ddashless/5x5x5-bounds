// Separate check of 5x5x5 steps 2+3 within T moves. Shares no code with j23.cpp. Reads tables t2 and t3 and tests them:
// A: every t2 entry v>0 has a move to v-1; only the goal is 0.  B: the same for all 2048 x 2,704,156 entries of t3.
// C: for random step 2 positions (or a list of index numbers), one labelling of the middle edges is fixed and all 2,704,156 wing placements are solved within T.
#include <bits/stdc++.h>
#include <immintrin.h>
#include <thread>
#include <atomic>
using namespace std;typedef uint8_t u8;typedef uint16_t u16;typedef uint32_t u32;typedef uint64_t u64;typedef array<int,3> C;
static int TH=4;template<class Fn>void par_for(u64 n,u64 st,Fn f){atomic<u64> i{0};vector<thread> t;for(int k=0;k<TH;k++)t.emplace_back([&]{for(;;){u64 b=i.fetch_add(st);if(b>=n)break;f(b,min(n,b+st));}});for(auto&x:t)x.join();}
static C turn(C c,int ax,int q){int a=(ax+1)%3,b=(ax+2)%3;while(q--){int t=c[a];c[a]=-c[b];c[b]=t;}return c;}
struct Mo{int ax,side,q,deep;array<u8,24> w,f;/*low wing slots 0-11, partner +12*/array<u8,16> t,x;int odd;bool in3;vector<u16> tm,xm;};
int main(int c,char**v){string dir=v[1];const int T=atoi(v[2]);string what=v[3];double fr=atof(v[4]);u32 seed=c>5?atoi(v[5]):1;string list=c>6?v[6]:"";if(getenv("TH"))TH=atoi(getenv("TH"));
  vector<Mo> mv;for(int ax=0;ax<3;ax++)for(int s:{1,-1})for(int q=1;q<4;q++)for(int d:{2,1}){if(d==1&&q!=2&&ax!=1)continue;Mo m;m.ax=ax;m.side=s;m.q=q;m.deep=d;m.in3=d==2||q==2;mv.push_back(m);}
  auto mid=[](C k){for(int&x:k)if(abs(x)==1)x=0;return k;};auto oth=[](C k){for(int&x:k)if(abs(x)==1)x=-x;return k;};
  vector<C> w;for(int x=-2;x<3;x++)for(int y=-2;y<3;y++)for(int z=-2;z<3;z++){C k{x,y,z},s{abs(x),abs(y),abs(z)};sort(s.begin(),s.end());if(s==C{1,2,2})w.push_back(k);}auto ix=[&](C k){return int(find(w.begin(),w.end(),k)-w.begin());};
  vector<int> set_(24,0),q{0};set_[0]=1;while(q.size()){int a=q.back();q.pop_back();for(auto&m:mv)if(m.q==2||(m.deep==2&&m.ax<2)){C k=w[a];for(int b:{ix(k[m.ax]*m.side>=m.deep?turn(k,m.ax,m.q):k),ix(mid(k)[m.ax]*m.side>=m.deep?turn(k,m.ax,m.q):k)})if(!set_[b])set_[b]=1,q.push_back(b);}}
  vector<C> sl;for(int i=0;i<24;i++)if(set_[i])sl.push_back(w[i]);if(sl.size()!=12)exit(puts("orbit"));for(int i=0;i<12;i++)sl.push_back(oth(sl[i]));auto is=[&](C k){return int(find(sl.begin(),sl.end(),k)-sl.begin());};
  // centre slots on the sides: axis 0 then axis 2, + face first, four turns; t-centres (1,0) and x-centres (1,1)
  vector<C> ct,cx;for(int ax:{0,2})for(int s:{3,-3})for(int i=0;i<4;i++){C a,b;a[ax]=b[ax]=s;a[(ax+1)%3]=1;a[(ax+2)%3]=0;b[(ax+1)%3]=b[(ax+2)%3]=1;ct.push_back(turn(a,ax,i));cx.push_back(turn(b,ax,i));}
  vector<u16> id(65536,0),un;for(int m=0;m<65536;m++)if(__builtin_popcount(m)==8)id[m]=un.size(),un.push_back(m);
  for(auto&m:mv){for(int i=0;i<24;i++){m.w[i]=is(sl[i][m.ax]*m.side>=m.deep?turn(sl[i],m.ax,m.q):sl[i]);m.f[i]=is(mid(sl[i])[m.ax]*m.side>=m.deep?turn(sl[i],m.ax,m.q):sl[i]);}m.odd=0;for(int i=0;i<24;i++)for(int j=0;j<i;j++)m.odd^=m.w[j]>m.w[i];
    for(int k=0;k<2;k++){auto&S=k?cx:ct;auto&o=k?m.x:m.t;for(int i=0;i<16;i++){C a=S[i],b=a[m.ax]*m.side>=m.deep?turn(a,m.ax,m.q):a;o[i]=find(S.begin(),S.end(),b)-S.begin();if(o[i]>15)exit(puts("centre"));}auto&tb=k?m.xm:m.tm;tb.resize(12870);for(int r=0;r<12870;r++){int z=0;for(int i=0;i<16;i++)if(un[r]>>i&1)z|=1<<o[i];tb[r]=id[z];}}}
  printf("turns %zu\n",mv.size());const u32 N2=12870u*12870*2,NY=2704156;const u32 goal=(id[255]*12870u+id[255])*2;auto go=[&](u32 p,const Mo&m){u32 a=p/2/12870,b=p/2%12870;return (m.tm[a]*12870u+m.xm[b])*2+((p&1)^m.odd);};
  vector<u8> d2(N2);{FILE*f=fopen((dir+"/t2.bin").c_str(),"rb");if(!f||fread(d2.data(),1,N2,f)!=N2)exit(puts("t2"));fclose(f);}
  if(what.find('A')!=string::npos){atomic<u64> bad{0};par_for(N2,1<<16,[&](u64 b,u64 e){for(u64 p=b;p<e;p++){int x=d2[p];if((x==0)!=(p==goal)||x>13){bad++;continue;}if(!x)continue;bool ok=false;for(auto&m:mv)if(d2[go(p,m)]==x-1){ok=true;break;}bad+=!ok;}});printf("A: %u entries, bad %llu\n",N2,(unsigned long long)bad);fflush(stdout);}
  // wing placements: 24-bit masks ordered by high half, then low half
  vector<u32> off(4097,0),in(4096),ys;{int k[13]={0};for(int i=0;i<4096;i++)in[i]=k[__builtin_popcount(i)]++;for(int i=0;i<4096;i++)off[i+1]=off[i]+k[12-__builtin_popcount(i)];if(off[4096]!=NY)exit(puts("NY"));ys.resize(NY);for(u32 h=0;h<4096;h++)for(u32 l=0;l<4096;l++)if(__builtin_popcount(h)+__builtin_popcount(l)==12)ys[off[h]+in[l]]=h<<12|l;}
  auto rk=[&](u32 y){return off[y>>12]+in[y&4095];};struct MM{vector<u32> a,b;u32 operator()(u32 y)const{return a[y&4095]|b[y>>12];}};auto mm=[&](const array<u8,24>&p){MM r;r.a.assign(4096,0);r.b.assign(4096,0);for(int i=0;i<4096;i++)for(int k=0;k<12;k++)if(i>>k&1)r.a[i]|=1u<<p[k],r.b[i]|=1u<<p[k+12];return r;};
  // labelling: for edge slot e, bit set if the low side of the middle piece there points at the high slot; always an even number
  auto lab=[](int c){return c|(__builtin_popcount(c)&1)<<11;};auto lmap=[&](int c,const array<u8,24>&f){int b=lab(c),r=0;for(int e=0;e<12;e++){int s=f[e+(b>>e&1?12:0)];if(s>=12)r|=1<<(s-12);}if(__builtin_popcount(r)&1)exit(puts("odd label"));return r&2047;};
  const u64 RB=(NY+1)/2;vector<u8> d3(2048*RB);{FILE*f=fopen((dir+"/t3.bin").c_str(),"rb");if(!f||fread(d3.data(),1,2048*RB,f)!=2048*RB)exit(puts("t3"));fclose(f);}auto g3=[&](int c,u32 r){return d3[c*RB+r/2]>>(r%2*4)&15;};
  if(what.find('B')!=string::npos){vector<const Mo*> m3;vector<MM> wm;for(auto&m:mv)if(m.in3)m3.push_back(&m),wm.push_back(mm(m.w));atomic<u64> bad{0},cnt{0};const u32 g=rk(4095);par_for(2048*fr,1,[&](u64 b,u64){int c=b;vector<int> c2;for(auto*m:m3)c2.push_back(lmap(c,m->f));for(u32 r=0;r<NY;r++){int x=g3(c,r);if((x==0)!=(c==0&&r==g)||x==15&&0){bad++;continue;}if(!x)continue;bool ok=false;for(size_t j=0;j<m3.size()&&!ok;j++)ok=g3(c2[j],rk(wm[j](ys[r])))==x-1;bad+=!ok;}cnt+=NY;});printf("B: %llu entries, bad %llu\n",(unsigned long long)cnt,(unsigned long long)bad);fflush(stdout);}
  if(what.find('C')!=string::npos){vector<array<u32,16>> ov(2048);par_for(2048,1,[&](u64 c,u64){array<u32,16> h{};for(u32 r=0;r<NY;r++)h[g3(c,r)]++;u32 s=0;for(int i=15;i>=0;i--){ov[c][i]=s;s+=h[i];}});int bm=15;for(int l=15;l>=0;l--)for(auto&o:ov)if(!o[l])bm=l;
    vector<u32> X;if(list.size()){ifstream f(list);u32 a;while(f>>a)X.push_back(a);}else{mt19937 g(seed);u64 want=fr;while(X.size()<want){u32 p=g()%N2;if(d2[p]+bm>T)X.push_back(p);}}printf("C: easiest labelling needs at most %d, target %d, positions %zu\n",bm,T,X.size());fflush(stdout);
    atomic<u64> open{0},sols{0},dn{0},fail{0};auto t0=time(0);par_for(X.size(),1,[&](u64 z,u64){u32 p0=X[z];mt19937 g(p0);struct S{array<u8,24> w,f;int n;};vector<S> ss;int lab0=-1;vector<u32> L;bool have=false,done=false;int d=d2[p0];
      function<bool(u32,const S&,int,int&)> dfs=[&](u32 p,const S&s,int lim,int&bud)->bool{if(s.n==lim){if(p==goal){ss.push_back(s);return true;}return false;}if(--bud<0)return true;array<u8,28> o;iota(o.begin(),o.end(),0);shuffle(o.begin(),o.end(),g);for(int j:o){auto&m=mv[j];u32 q=go(p,m);if(s.n+1+d2[q]>lim)continue;S t;t.n=s.n+1;for(int i=0;i<24;i++)t.w[i]=m.w[s.w[i]],t.f[i]=m.f[s.f[i]];if(dfs(q,t,lim,bud))return true;}return false;};
      S e;iota(e.w.begin(),e.w.end(),0);iota(e.f.begin(),e.f.end(),0);e.n=0;
      for(int rd=0;rd<400&&!done;rd++){ss.clear();int lim=d+(rd<1?0:rd<6?rd%2:rd%4);for(int i=0;i<(rd?64:24);i++){int bud=20000;dfs(p0,e,lim,bud);}if(ss.empty())continue;
        if(lab0<0){double best=1e99;for(int c=0;c<2048;c++){double a=0;for(auto&s:ss){u32 o=ov[lmap(c,s.f)][min(15,T-s.n)];a+=o?log(o/(double)NY):-1000;}if(a<best)best=a,lab0=c;}}
        sort(ss.begin(),ss.end(),[&](const S&a,const S&b){return ov[lmap(lab0,a.f)][min(15,T-a.n)]<ov[lmap(lab0,b.f)][min(15,T-b.n)];});
        for(auto&s:ss){int l=min(15,T-s.n),c=lmap(lab0,s.f);sols++;if(!ov[c][l]){done=true;break;}MM M=mm(s.w);const u8*row=&d3[c*RB];auto bad=[&](u32 y){u32 r=rk(M(y));return (row[r/2]>>(r%2*4)&15)>l;};if(!have){have=true;for(u32 y:ys)if(bad(y))L.push_back(y);}else{size_t k=0;for(u32 y:L){L[k]=y;k+=bad(y);}L.resize(k);}if(L.empty()){done=true;break;}}}
      if(!done){open+=L.size();fail++;}if(++dn%1000==0)fprintf(stderr,"%llu done, not finished %llu, %lds\n",(unsigned long long)dn,(unsigned long long)fail,time(0)-t0);});
    printf("C: positions %zu, solutions %llu, not finished %llu (open pairs %llu)\n",X.size(),(unsigned long long)sols,(unsigned long long)fail,(unsigned long long)open);}
}
