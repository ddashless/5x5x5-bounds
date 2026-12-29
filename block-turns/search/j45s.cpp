// Joins edge stages 4 and 5: every (X,D) solved within T moves? X = low to high wings (exact table t4), D = midge to low wing (bounds in t5).
// Signed version: every (X, sign) is taken with the D that end even; only the even entries of t5 are used. Table t4s.
// usage: j45s T slack listcap part/n
#include "e5.h"
static vector<u8> load(const char*f){vector<u8> d(FC[0]);FILE*h=fopen(f,"rb");if(!h||fread(d.data(),1,d.size(),h)!=d.size())abort();fclose(h);return d;}
int main(int ac,char**av){const int T=atoi(av[1]),SL=atoi(av[2]);double frac=atof(av[3]);int pi=0,pn=1;if(ac>4)sscanf(av[4],"%d/%d",&pi,&pn);const int TH=ac>5?atoi(av[5]):4;Edge E;const u32 N=FC[0];auto t4=load("t4s.bin"),t5=load("t5.bin");
  auto sg=[](u32 q){int s=0;for(int i=1;i<12;i++)s+=q/FC[i],q%=FC[i];return s&1;};{atomic<u32> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&]{for(;;){u32 b=ni.fetch_add(1<<16);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<16));r++)if(sg(r))t5[r]=0;}});for(auto&x:th)x.join();}/* odd entries never looked up: a word is used only when it ends with the right sign */
  auto ev=[&](u32 r){P x=unr(r&~1u);return sg(r&~1u)?unr(r|1):x;};int m5=0;vector<u64> h5(40),h4(40);for(u8 x:t5)h5[min<int>(x,39)]++;for(u8 x:t4)h4[min<int>(x,39)]++;for(int i=0;i<39;i++)if(h5[i])m5=i;if(h5[39]){puts("t5 not complete");return 1;}
  int m4=0;for(int i=0;i<39;i++)if(h4[i])m4=i;printf("stage maxima %d and %d, target %d\n",m4,m5,T);
  int nm=E.mv.size();vector<int> ms;for(auto&m:E.mv)ms.push_back(sg(rnk(m.l))^sg(rnk(m.m)));vector<P> li(nm),mi(nm);for(int i=0;i<nm;i++)li[i]=inv(E.mv[i].l),mi[i]=inv(E.mv[i].m);
  // tails: tail[t] = positions with bound >= t, needed for t = T-d+1
  vector<vector<u32>> tail(60);for(int d=0;d<=m4;d++){int t=T-d+1;if(t>m5)continue;u64 c=0;for(int i=t;i<=m5;i++)c+=h5[i];tail[t].reserve(c);for(u32 r=0;r<N;r++)if(t5[r]>=t)tail[t].push_back(r);printf("X at distance %d (%llu): needs D at %d or more: %llu\n",d,(unsigned long long)h4[d],t,(unsigned long long)c);}fflush(stdout);
  vector<vector<u32>> Xs(TH);{atomic<u32> ni{0};vector<thread> th;for(int t=0;t<TH;t++)th.emplace_back([&,t]{for(;;){u32 b=ni.fetch_add(1<<16);if(b>=N)break;for(u32 r=b;r<min(N,b+(1u<<16));r++)if(t4[r]<40&&T-t4[r]+1<=m5){P X=ev(r);bool c=true;for(size_t k=0;k<E.sy.size()&&c;k++){P y=cmp_(cmp_(E.sy[k][0],X),E.sy[k][1]);if(E.swp[k])y=inv(y);u32 q=(rnk(y)&~1u)|(r&1);if(t4[q]!=t4[r])abort();c=q>=r;}if(c)Xs[t].push_back(r);}}});for(auto&x:th)x.join();}
  vector<u32> X;for(auto&p:Xs)X.insert(X.end(),p.begin(),p.end());sort(X.begin(),X.end());mt19937 g0(3);shuffle(X.begin(),X.end(),g0);if(frac<1)X.resize(max<size_t>(1,X.size()*frac));if(pn>1){vector<u32> y;for(size_t i=pi;i<X.size();i+=pn)y.push_back(X[i]);X.swap(y);}
  map<int,int> hx;for(u32 x:X)hx[t4[x]]++;printf("X to do %zu:",X.size());for(auto&[d,c]:hx)printf(" %d:%d",d,c);puts("");fflush(stdout);
  atomic<size_t> xi{0};atomic<u64> open{0},words{0};vector<array<u32,2>> left;mutex mu;auto t0=chrono::steady_clock::now();vector<thread> th;vector<atomic<u64>> opn(40);
  for(int t=0;t<TH;t++)th.emplace_back([&,t]{mt19937 g(t+100*pi);vector<u32> A;for(;;){size_t i=xi++;if(i>=X.size())break;u32 xr=X[i];int d=t4[xr];bool first=true;A.clear();u64 nw=0;
      // word w = (l,m): D ends at l D m^-1
      auto use=[&](P l,P mm,int len){nw++;int lim=T-len;P minv=inv(mm);if(first){first=false;auto&B=tail[lim+1];P linv=inv(l);A.resize(B.size());for(size_t j=0;j<B.size();j++)A[j]=rnk(cmp_(cmp_(linv,unr(B[j])),mm));return A.empty();}
        size_t m=0;const size_t n=A.size();u32 q[32];for(size_t j=0;j<n;j+=32){int c=min<size_t>(32,n-j);for(int k=0;k<c;k++){q[k]=rnk(cmp_(cmp_(l,unr(A[j+k])),minv));__builtin_prefetch(&t5[q[k]]);}for(int k=0;k<c;k++){u32 a=A[j+k];A[m]=a;m+=t5[q[k]]>lim;}}A.resize(m);return m==0;};
      function<bool(P,P,P,int,int,int)> dfs=[&](P x,P l,P mm,int used,int lim,int sn)->bool{if(eq(x,E.id)&&!sn&&used==lim)return use(l,mm,used);int o[32];for(int j=0;j<nm;j++)o[j]=j;for(int j=nm-1;j>0;j--)swap(o[j],o[g()%(j+1)]);for(int z=0;z<nm;z++){int j=o[z];auto&m=E.mv[j];P y=cmp_(cmp_(m.h,x),li[j]);int s2=sn^ms[j];if(used+1+t4[(rnk(y)&~1u)|s2]>lim)continue;if(dfs(y,cmp_(m.l,l),cmp_(m.m,mm),used+1,lim,s2))return true;}return false;};
      P x0=ev(xr);for(int s=0;s<=SL;s++)if(dfs(x0,E.id,E.id,0,d+s,xr&1))break;
      words+=nw;if(A.size()){open+=A.size();opn[d]+=A.size();lock_guard<mutex> k(mu);for(u32 a:A)left.push_back({xr,a});}
      if(i%max<size_t>(1,X.size()/20)==0){fprintf(stderr,"  %zu/%zu open %llu words %llu %.0fs\n",i,X.size(),(unsigned long long)open.load(),(unsigned long long)words.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());}}});
  for(auto&x:th)x.join();printf("T %d: open %llu, words %llu, %.0fs;",T,(unsigned long long)open.load(),(unsigned long long)words.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());for(int d=0;d<40;d++)if(opn[d])printf(" %d:%llu",d,(unsigned long long)opn[d].load());puts("");
  if(frac>=1){FILE*f=fopen(("res/j45s."+to_string(T)+"."+to_string(pi)+"-"+to_string(pn)).c_str(),"wb");fwrite(left.data(),8,left.size(),f);fclose(f);}}
