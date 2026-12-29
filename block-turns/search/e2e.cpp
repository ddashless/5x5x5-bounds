// End-to-end test of the joins on random cubes: scramble inside the group after step 1, then solve steps 2+3 within 22 and 4+5 within 30.
// Prints scramble and solution turn by turn (axis side power wide), to be replayed by e2e.py on a separate sticker model.
#include "s23.h"
#include "s2.h"
#define main main_unused
#define Q Qe
#undef WQ
#include "e5.h"
#undef main
#undef Q
int main(int ac,char**av){int cnt=atoi(av[1]);S3 s;S2 z;Edge E;mt19937 g(atoi(av[2]));auto ld=[](const char*f,size_t n){vector<u8> d(n);FILE*h=fopen(f,"rb");if(!h||fread(d.data(),1,n,h)!=n)abort();fclose(h);return d;};
  auto d2=ld("t2.bin",S2::N),t4=ld("t4s.bin",FC[0]),t5=ld("t5.bin",FC[0]);const size_t RB=(s.NY+1)/2;auto d3=ld("t3.bin",2048*RB);auto M=macros(E,4,8);
  // halves with their turns
  struct Hf{P l,h,m;vector<int> t;};vector<Hf> hf{{E.id,E.id,E.id,{}}};for(size_t b=0,d=0;d<4;d++){size_t e=hf.size();for(;b<e;b++)for(size_t j=0;j<E.mv.size();j++){if(hf[b].t.empty()&&!E.mv[j].wide)continue;auto&m=E.mv[j];Hf n{cmp_(m.l,hf[b].l),cmp_(m.h,hf[b].h),cmp_(m.m,hf[b].m),hf[b].t};n.t.push_back(j);hf.push_back(n);}}
  auto key=[](P a,P b,P c){array<u64,6> k;memcpy(&k,&a,16);memcpy(&k[2],&b,16);memcpy(&k[4],&c,16);return k;};map<array<u64,6>,int> hm;for(size_t i=0;i<hf.size();i++)hm.emplace(key(hf[i].l,hf[i].h,hf[i].m),i);
  auto sg=[](u32 q){int s=0;for(int i=1;i<12;i++)s+=q/FC[i],q%=FC[i];return s&1;};auto seq=[&](const Mac&a){P li=inv(a.l),mi=inv(a.m);for(auto&h:hf){auto it=hm.find(key(cmp_(h.l,li),cmp_(h.h,li),cmp_(h.m,mi)));if(it!=hm.end()&&(int)(h.t.size()+hf[it->second].t.size())==a.len){vector<int> r=h.t;auto&b=hf[it->second].t;for(int k=b.size()-1;k>=0;k--){auto&q=Qe.mv[E.mv[b[k]].mv];for(size_t j=0;j<E.mv.size();j++){auto&p=Qe.mv[E.mv[j].mv];if(p.ax==q.ax&&p.side==q.side&&p.wide==q.wide&&p.pw==4-q.pw)r.push_back(j);}}return r;}}printf("no word\n");abort();};
  int mx1=0,mx2=0;for(int it=0;it<cnt;it++){array<int,24> W,Mr;array<int,48> C;iota(W.begin(),W.end(),0);iota(Mr.begin(),Mr.end(),0);iota(C.begin(),C.end(),0);
    auto ap=[&](const Mv&m){for(int&x:W)x=m.W[x];for(int&x:Mr)x=m.M[x];for(int&x:C)x=m.C[x];printf(" %d,%d,%d,%d",m.ax,m.side,m.pw,(int)m.wide);};
    printf("S");for(int i=0;i<150;i++)ap(Q.mv[g()%Q.mv.size()]);printf(" A");
    int mk[2]={0,0},pa=0;for(int i=0;i<16;i++){int c=C[i];if(c/16==1)abort();mk[c%16/8]|=1<<S2::slotOf(c);}for(int i=0;i<24;i++)for(int j=0;j<i;j++)pa^=W[j]>W[i];u32 x=(z.id[mk[0]]*12870u+z.id[mk[1]])*2+pa;
    int c0=g()%2048,f=S3::full(c0);bool lowf[24];for(int i=0;i<24;i++){int n=s.num[Mr[i]];lowf[i]=(n>=12)==(f>>(n%12)&1);}u32 y0=0;for(int i=0;i<24;i++)if(lowf[i])y0|=1u<<s.num[W[i]];
    typedef array<u8,24> P24;vector<int> w,best;int n1=0;function<bool(u32,u32,int,int,int)> dfs=[&](u32 p,u32 y,int c,int used,int lim)->bool{if(used==lim){if(p!=z.goal)return false;u32 r=s.rk(y);return used+(d3[c*RB+r/2]>>(r%2*4)&15)<=22;}int o=g()%28;for(int q=0;q<28;q++){int j=(q+o)%28;u32 p2=z.go(p,j);if(used+1+d2[p2]>lim)continue;w.push_back(j);if(dfs(p2,S3::mapmask(y,s.wp[j]),S3::cmove(c,s.mp[j]),used+1,lim))return true;w.pop_back();}return false;};
    bool ok=false;for(int sl=0;sl<4&&!ok;sl++)if(d2[x]+sl<=22)ok=dfs(x,y0,c0,0,d2[x]+sl);if(!ok){puts(" FAIL23");continue;}
    u32 y=y0;int c=c0;for(int j:w){ap(Q.mv[j]);y=S3::mapmask(y,s.wp[j]);c=S3::cmove(c,s.mp[j]);n1++;}
    for(;;){u32 r=s.rk(y);int d=d3[c*RB+r/2]>>(r%2*4)&15;if(!d)break;bool got=false;for(size_t k=0;k<s.mv.size();k++){int j=s.mv[k];u32 y2=S3::mapmask(y,s.wp[j]);int c2=S3::cmove(c,s.mp[j]);u32 r2=s.rk(y2);if((d3[c2*RB+r2/2]>>(r2%2*4)&15)==d-1){y=y2;c=c2;ap(Q.mv[j]);n1++;got=true;break;}}if(!got)abort();}
    printf(" B");mx1=max(mx1,n1);PU D,X;D.p=X.p=E.id;for(int i=0;i<24;i++)if(lowf[i]){int pi=s.part[i];if(!E.isl[Mr[i]]||!E.isl[W[i]]||E.isl[W[pi]]){printf(" BAD3");break;}D.b[E.eo[Mr[i]]]=E.eo[W[i]];X.b[E.eo[W[i]]]=E.eo[W[pi]];}
    vector<int> v;P Df;function<bool(P,P,int,int)> f4=[&](P Xc,P Dc,int used,int lim)->bool{u32 dr=rnk(Dc);u32 k=(rnk(Xc)&~1u)|sg(dr);if(used+t4[k]>lim)return false;if(used==lim){if(used+t5[dr]>30)return false;Df=Dc;return true;}int o=g()%20;for(int q=0;q<20;q++){int j=(q+o)%20;auto&m=E.mv[j];v.push_back(j);if(f4(cmp_(cmp_(m.h,Xc),inv(m.l)),cmp_(cmp_(m.l,Dc),inv(m.m)),used+1,lim))return true;v.pop_back();}return false;};
    if(sg(rnk(X.p))){puts(" ODDX");continue;}int n2=0;ok=false;for(int l=t4[(rnk(X.p)&~1u)|sg(rnk(D.p))];l<=17&&!ok;l++)ok=f4(X.p,D.p,0,l);if(!ok){puts(" FAIL45");continue;}
    auto e2=[&](int j){for(auto&m:Q.mv){auto&q=Qe.mv[E.mv[j].mv];if(m.ax==q.ax&&m.side==q.side&&m.pw==q.pw&&m.wide==q.wide){ap(m);n2++;return;}}abort();};for(int j:v)e2(j);
    while(t5[rnk(Df)]){int d=t5[rnk(Df)];bool got=false;for(auto&a:M){if(a.len>d)break;P N=cmp_(cmp_(a.l,Df),inv(a.m));if(t5[rnk(N)]<=d-a.len){if(a.len==1){for(size_t j=0;j<E.mv.size();j++)if(!E.mv[j].wide&&eq(E.mv[j].l,a.l)&&eq(E.mv[j].m,a.m)){e2(j);break;}}else for(int j:seq(a))e2(j);Df=N;got=true;break;}}if(!got){printf(" STUCK");break;}}
    mx2=max(mx2,n2);printf(" E\n");}
  fprintf(stderr,"longest %d and %d\n",mx1,mx2);}
