// Edge stages of the 5x5x5 inside U,D,R,L,F2,B2 and wide half turns. Slots 0..11; low wing, high wing, midge permutations.
#pragma once
#include "c5.h"
#include <immintrin.h>
static Cube Q;typedef __m128i P;
static inline P cmp_(P a,P b){return _mm_shuffle_epi8(a,b);} // (a after b)[i]=a[b[i]]
union PU{P p;u8 b[16];};
static inline P inv(P x){PU a,r;a.p=x;r.p=x;for(int i=0;i<16;i++)r.b[a.b[i]]=i;return r.p;}
static inline bool eq(P a,P b){return _mm_movemask_epi8(_mm_cmpeq_epi8(a,b))==0xffff;}
static const u32 FC[13]={479001600,39916800,3628800,362880,40320,5040,720,120,24,6,2,1,1};
static inline u32 rnk(P x){u64 lo=_mm_cvtsi128_si64(x);u32 hi=_mm_extract_epi32(x,2);u32 u=0,r=0;for(int i=0;i<8;i++){u32 v=lo&15;lo>>=8;r+=(v-__builtin_popcount(u&((1u<<v)-1)))*FC[i+1];u|=1u<<v;}for(int i=8;i<11;i++){u32 v=hi&15;hi>>=8;r+=(v-__builtin_popcount(u&((1u<<v)-1)))*FC[i+1];u|=1u<<v;}return r;}
static inline P unr(u32 r){PU a;u32 f=0xfff;for(int i=0;i<12;i++){int d=i<11?r/FC[i+1]:0;if(i<11)r%=FC[i+1];int v=_tzcnt_u32(_pdep_u32(1u<<d,f));a.b[i]=v;f&=~(1u<<v);}for(int i=12;i<16;i++)a.b[i]=i;return a.p;}
struct EM{P l,h,m;int mv;bool wide;};
struct Edge{vector<EM> mv;int lo[12],hi[12],eo[24];bool isl[24];vector<array<P,2>> sy;vector<bool> swp;P id;
  Edge(){id=unr(0);int part[24];for(int i=0;i<24;i++){V v=Q.wing[i];for(int&c:v)if(abs(c)==1)c=-c;part[i]=Q.wi.at(v);}
    auto allowed=[&](const Mv&m){return m.pw==2||(!m.wide&&m.ax!=2);}; // axis 2 = F,B only by half turns
    int col[24];fill(col,col+24,-1);int nc=0;for(int s=0;s<24;s++)if(col[s]<0){vector<int> st{s};col[s]=nc;while(st.size()){int x=st.back();st.pop_back();for(auto&m:Q.mv)if(allowed(m))for(int y:{(int)m.W[x],(int)m.M[x]})if(col[y]<0)col[y]=nc,st.push_back(y);}nc++;}
    if(nc!=2){printf("orbits %d\n",nc);abort();}int n=0;for(int i=0;i<24;i++)if(col[i]==0){if(col[part[i]]!=1)abort();lo[n]=i;hi[n]=part[i];eo[i]=eo[part[i]]=n;isl[i]=1;isl[part[i]]=0;n++;}
    for(int j=0;j<(int)Q.mv.size();j++)if(allowed(Q.mv[j])){auto&m=Q.mv[j];PU l,h,k;l.p=h.p=k.p=id;for(int e=0;e<12;e++){l.b[e]=eo[m.W[lo[e]]];h.b[e]=eo[m.W[hi[e]]];k.b[e]=eo[m.M[lo[e]]];if(!isl[m.M[lo[e]]])abort();}mv.push_back({l.p,h.p,k.p,j,m.wide});}
    for(int sw=0;sw<2;sw++)for(int b=0;b<8;b++){PU s;s.p=id;int fl=-1;for(int i=0;i<24;i++){V v=Q.wing[i],u;u[sw?1:0]=v[0]*(b&1?-1:1);u[sw?0:1]=v[1]*(b&2?-1:1);u[2]=v[2]*(b&4?-1:1);int t=Q.wi.at(u);if(isl[i])s.b[eo[i]]=eo[t];int f=isl[t]!=isl[i];if(fl<0)fl=f;if(fl!=f)abort();}sy.push_back({s.p,inv(s.p)});swp.push_back(fl);
      for(auto&m:mv){auto cj=[&](P x){return cmp_(cmp_(sy.back()[0],x),sy.back()[1]);};bool ok=false;for(auto&q:mv)ok|=eq(cj(m.m),q.m)&&eq(cj(fl?m.h:m.l),q.l)&&eq(cj(fl?m.l:m.h),q.h);if(!ok)abort();}}
  }};
struct Mac{P l,m;u8 len;};
// words (starting and ending with a wide turn, or one outer turn) with l==h, up to length 2*HL
static vector<Mac> macros(const Edge&E,int HL,int maxl){struct R{P l,h,m,x;u8 len,last;};vector<R> lay{{E.id,E.id,E.id,E.id,0,255}},all;
  auto lt=[](P a,P b){return memcmp(&a,&b,16);};
  for(int d=1;d<=HL;d++){vector<R> nx;for(auto&r:lay)for(size_t j=0;j<E.mv.size();j++){auto&m=E.mv[j];if(d==1&&!m.wide)continue;if(r.last!=255){auto&a=Q.mv[E.mv[r.last].mv],&b=Q.mv[m.mv];if(a.ax==b.ax&&!(r.last<j&&!(a.side==b.side&&a.wide==b.wide)))continue;}
      P l=cmp_(m.l,r.l),h=cmp_(m.h,r.h),k=cmp_(m.m,r.m);nx.push_back({l,h,k,cmp_(inv(l),h),(u8)d,(u8)j});}
    sort(nx.begin(),nx.end(),[&](const R&a,const R&b){int z=lt(a.l,b.l);if(!z)z=lt(a.h,b.h);if(!z)z=lt(a.m,b.m);return z<0;});nx.erase(unique(nx.begin(),nx.end(),[&](const R&a,const R&b){return eq(a.l,b.l)&&eq(a.h,b.h)&&eq(a.m,b.m);}),nx.end());all.insert(all.end(),nx.begin(),nx.end());lay.swap(nx);fprintf(stderr,"half %d: %zu\n",d,lay.size());}
  // a followed by the reverse of b: l = lb^-1 la, h = hb^-1 ha ; equal iff hb lb^-1 = ha la^-1
  for(auto&r:all)r.x=cmp_(r.h,inv(r.l));sort(all.begin(),all.end(),[&](const R&a,const R&b){int z=lt(a.x,b.x);return z<0||(z==0&&a.len<b.len);});
  struct K{P l,m;bool operator<(const K&o)const{int z=memcmp(&l,&o.l,16);return z<0||(z==0&&memcmp(&m,&o.m,16)<0);}};vector<pair<K,u8>> v;
  auto add=[&](P l,P m,int len){if(len<=maxl)v.push_back({{l,m},(u8)len});};
  for(auto&m:E.mv)if(!m.wide)add(m.l,m.m,1);
  for(size_t i=0;i<all.size();){size_t j=i;while(j<all.size()&&eq(all[j].x,all[i].x))j++;bool tr=eq(all[i].x,E.id);for(size_t a=i;a<j;a++){if(tr)add(all[a].l,all[a].m,all[a].len);if(!tr||1)for(size_t b=i;b<j;b++)if(a!=b&&all[a].len+all[b].len<=maxl)add(cmp_(inv(all[b].l),all[a].l),cmp_(inv(all[b].m),all[a].m),all[a].len+all[b].len);}
    if(v.size()>60000000){sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end(),[](auto&a,auto&b){return !(a.first<b.first)&&!(b.first<a.first);}),v.end());}i=j;}
  sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end(),[](auto&a,auto&b){return !(a.first<b.first)&&!(b.first<a.first);}),v.end());
  // drop words that are an outer turn times a word one shorter
  vector<Mac> o;auto find=[&](P l,P m,int len){K k{l,m};auto it=lower_bound(v.begin(),v.end(),make_pair(k,(u8)0));return it!=v.end()&&!(k<it->first)&&!(it->first<k)&&it->second<=len;};
  for(auto&[k,len]:v){if(eq(k.l,E.id)&&eq(k.m,E.id))continue;bool dom=false;if(len>1)for(auto&m:E.mv)if(!m.wide){if(find(cmp_(m.l,k.l),cmp_(m.m,k.m),len-1)||find(cmp_(k.l,m.l),cmp_(k.m,m.m),len-1)){dom=true;break;}}if(!dom)o.push_back({k.l,k.m,len});}
  stable_sort(o.begin(),o.end(),[](const Mac&a,const Mac&b){return a.len<b.len;});return o;}
