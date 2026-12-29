// Separate check of 5x5x5 step 6 (all centres, edges stay paired) within T moves. No code shared with full.cpp.
// Input: the word list m4.bin (confirmed by ind5.py) and two untrusted tables of bounds. For every entry v>5 a word of a turns to an entry <= v-a must exist;
// entries at most 5 must be reached by words of 5 turns in total from the solved state. Then every bound is true, and the largest bound is the answer.
#include <bits/stdc++.h>
#include <thread>
#include <atomic>
#include <sys/mman.h>
#include <fcntl.h>
using namespace std;typedef uint8_t u8;typedef uint16_t u16;typedef uint32_t u32;typedef uint64_t u64;typedef array<int,3> C;
static C turn(C c,int ax,int q){int a=(ax+1)%3,b=(ax+2)%3;while(q--){int t=c[a];c[a]=-c[b];c[b]=t;}return c;}
int main(int c,char**v){string hi=v[2],lo=v[3];int pi=0,pn=1;if(c>4)sscanf(v[4],"%d/%d",&pi,&pn);const int TH=4;
  vector<C> ce;for(int ax=0;ax<3;ax++)for(int k=0;k<2;k++)for(int s:{3,-3})for(int i=0;i<4;i++){C a;a[ax]=s;a[(ax+1)%3]=1;a[(ax+2)%3]=k;ce.push_back(turn(a,ax,i));}auto ix=[&](C a){int r=find(ce.begin(),ce.end(),a)-ce.begin();if(r>47)exit(puts("centre"));return r;};
  vector<int> un,id(256,0);for(int m=0;m<256;m++)if(__builtin_popcount(m)==4)id[m]=un.size(),un.push_back(m);
  struct W{array<array<u8,70>,6> p;int len;};auto make=[&](const array<int,48>&o,int len){W w;w.len=len;for(int h=0;h<6;h++)for(int a=0;a<70;a++){int z=0;for(int i=0;i<8;i++)if(un[a]>>i&1){int t=o[8*h+i]-8*h;if(t<0||t>7)exit(puts("leaves its axis"));z|=1<<t;}w.p[h][a]=id[z];}return w;};
  map<array<array<u8,70>,6>,int> best;{FILE*f=fopen(v[1],"rb");u8 b[49];while(fread(b,1,49,f)==49){array<int,48> o;for(int i=0;i<48;i++)o[i]=b[i];auto w=make(o,b[48]);auto it=best.emplace(w.p,w.len);if(!it.second)it.first->second=min(it.first->second,w.len);}fclose(f);}
  for(int ax=0;ax<3;ax++)for(int s:{1,-1})for(int q=1;q<4;q++){array<int,48> o;for(int i=0;i<48;i++)o[i]=ce[i][ax]*s>=2?ix(turn(ce[i],ax,q)):i;best[make(o,1).p]=1;}
  vector<W> ws;for(auto&[p,l]:best){bool e=true;for(auto&h:p)for(int i=0;i<70;i++)e&=h[i]==i;if(!e)ws.push_back({p,l});}
  // drop words that are an outer turn followed by a shorter word: the outer turn is tried on its own
  vector<W> o1;for(auto&w:ws)if(w.len==1)o1.push_back(w);auto comp=[&](const W&a,const W&b){array<array<u8,70>,6> r;for(int h=0;h<6;h++)for(int i=0;i<70;i++)r[h][i]=b.p[h][a.p[h][i]];return r;};
  stable_sort(ws.begin(),ws.end(),[](const W&a,const W&b){return a.len<b.len;});const int NW=ws.size();printf("words %d, longest %d\n",NW,ws.back().len);
  struct Y{int hm[6];array<u8,70> p[6];};vector<Y> sy;for(int b=0;b<16;b++){Y y;for(int h=0;h<6;h++){int o[8];for(int i=0;i<8;i++){C u=ce[8*h+i];if(b&1)u[0]=-u[0];if(b&2)u[1]=-u[1];if(b&4)u[2]=-u[2];if(b&8)swap(u[0],u[1]);o[i]=ix(u);}y.hm[h]=o[0]/8;bool fl=o[0]%8>=4;for(int a=0;a<70;a++){int z=0;for(int i=0;i<8;i++)if(un[a]>>i&1)z|=1<<(o[i]%8);y.p[h][a]=id[fl?z^255:z];}}sy.push_back(y);}
  const u32 N=4900*4900;auto sx=[&](const Y&y,u32 x){int d[4],e[4]={int(x/343000),int(x/4900%70),int(x/70%70),int(x%70)};for(int h=0;h<4;h++)d[y.hm[h]]=y.p[h][e[h]];return ((d[0]*70u+d[1])*70+d[2])*70+d[3];};
  vector<u32> rep(N);vector<u8> rk(N);vector<u32> X,num(N,0);for(u32 x=0;x<N;x++){u32 m=x;int k=0;for(int j=1;j<16;j++){u32 y=sx(sy[j],x);if(y<m)m=y,k=j;}rep[x]=m;rk[x]=k;if(m==x){num[x]=X.size();X.push_back(x);}}const u32 R=X.size();printf("rows %u of 4900\n",R);fflush(stdout);
  auto mp=[&](string f){int fd=open(f.c_str(),O_RDONLY);void*p=mmap(0,(size_t)R*2450,PROT_READ,MAP_SHARED,fd,0);if(fd<0||p==MAP_FAILED||lseek(fd,0,SEEK_END)!=(off_t)R*2450)exit(puts("table"));return(const u8*)p;};const u8*H=mp(hi),*Lw=mp(lo);
  auto val=[&](size_t r,int q){int s=q&1?4:0,h=H[r*2450+q/2]>>s&15;return h?19+h:5+(Lw[r*2450+q/2]>>s&15);};
  // entries at most 5, built up from the solved state
  map<u64,int> near;/* with the exact number of turns: a table entry of 5 only says at most 5 */{int s=id[15];u64 g=0;for(int h=0;h<6;h++)g=g*70+s;vector<set<u64>> lay{{g}};near[g]=0;for(int n=1;n<=5;n++){set<u64> z;for(auto&w:ws)if(w.len<=n)for(u64 a:lay[n-w.len]){int d[6];u64 t=a;for(int h=5;h>=0;h--)d[h]=w.p[h][t%70],t/=70;u64 y=0;for(int h=0;h<6;h++)y=y*70+d[h];if(near.emplace(y,n).second)z.insert(y);}lay.push_back(z);}printf("positions within 5: %zu\n",near.size());}
  vector<array<vector<u16>,2>> mv(NW);for(int a=0;a<NW;a++)for(int s=0;s<2;s++){mv[a][s].resize(4900);for(int i=0;i<4900;i++)mv[a][s][i]=ws[a].p[2*s][i/70]*70+ws[a].p[2*s+1][i%70];}
  // the third axis per word and symmetry
  vector<array<array<u8,70>,2>> t3((size_t)NW*16);for(int a=0;a<NW;a++)for(int k=0;k<16;k++)for(int h=0;h<2;h++)for(int i=0;i<70;i++)t3[a*16+k][h][i]=sy[k].p[4+h][ws[a].p[4+h][i]];for(auto&y:sy)if(y.hm[4]!=4||y.hm[5]!=5)exit(puts("axis"));
  vector<array<u64,40>> hs(TH);for(auto&h:hs)h.fill(0);atomic<u32> ri{(u32)((u64)R*pi/pn)};const u32 RE=(u64)R*(pi+1)/pn;atomic<u64> bad{0},rows{0};auto t0=time(0);mutex mu;vector<thread> th;
  for(int t=0;t<TH;t++)th.emplace_back([&,t]{struct E{u16 q;u8 v;};vector<E> A;for(;;){u32 b=ri.fetch_add(64);if(b>=RE)break;for(u32 r=b;r<min(RE,b+64);r++){A.clear();const u32 x=X[r];int mx=0;for(int q=0;q<4900;q++){int z=val(r,q);hs[t][z]++;if(z==5){u64 y=(u64)x*4900+q;if(!near.count(y)){bad++;}}else A.push_back({(u16)q,(u8)z}),mx=max(mx,z);}
        for(int a=0;a<NW&&A.size();a++){u32 y=mv[a][0][x/4900]*4900u+mv[a][1][x%4900];u32 rr=num[rep[y]];auto&T=t3[a*16+rk[y]];const int l=ws[a].len;const u8*h=H+(size_t)rr*2450,*w=Lw+(size_t)rr*2450;__builtin_prefetch(h);size_t k=0;for(auto e:A){int q=T[0][e.q/70]*70+T[1][e.q%70],s=q&1?4:0,z=h[q/2]>>s&15;z=z?19+z:5+(w[q/2]>>s&15);A[k]=e;k+=z+l>e.v;}A.resize(k);}
        // second look, with exact turns below 5; rows with a symmetry of their own: the stored row need not be symmetric, and every symmetry that leads to it is valid
        if(A.size())for(int a=0;a<NW&&A.size();a++){u32 y=mv[a][0][x/4900]*4900u+mv[a][1][x%4900];const int l=ws[a].len;size_t rr=num[rep[y]];for(int j=0;j<16&&A.size();j++)if(sx(sy[j],y)==rep[y]){auto&T=t3[a*16+j];size_t k=0;for(auto e:A){int q=T[0][e.q/70]*70+T[1][e.q%70],z=val(rr,q);if(z==5){auto it=near.find((u64)X[rr]*4900+q);if(it!=near.end())z=it->second;}A[k]=e;k+=z+l>e.v;}A.resize(k);}}
        if(A.size()){bad+=A.size();lock_guard<mutex> g(mu);if(bad<200)printf("not confirmed: row %u, %zu entries, first %d bound %d\n",r,A.size(),A[0].q,A[0].v);}if(++rows%20000==0)fprintf(stderr,"%llu rows, bad %llu, %lds\n",(unsigned long long)rows,(unsigned long long)bad,time(0)-t0);}}});
  for(auto&x:th)x.join();printf("part %d/%d: rows %llu, entries not confirmed %llu, %lds; entries by bound (one per symmetry class of rows):",pi,pn,(unsigned long long)rows,(unsigned long long)bad,time(0)-t0);for(int i=0;i<40;i++){u64 s=0;for(auto&h:hs)s+=h[i];if(s)printf(" %d:%llu",i,(unsigned long long)s);}puts("");return bad>0;}
