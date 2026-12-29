// Finds all words that keep every edge paired and start and end with a wide turn, up to length 2*L, as centre permutations with least length.
#include "c5.h"
static Cube Q;typedef array<u8,24> P24;typedef array<u8,48> P48;
struct H{u64 k;u32 id;};struct N{P24 key;P48 c;u32 par;u8 m,len;};
static u64 h24(const u8*p){u64 a,b,c;memcpy(&a,p,8);memcpy(&b,p+8,8);memcpy(&c,p+16,8);a=(a*0x9E3779B97F4A7C15ull)^(b+0x632BE59BD9B4E019ull);a^=a>>29;a=(a*0xBF58476D1CE4E5B9ull)^c;a^=a>>32;a*=0x94D049BB133111EBull;return a^(a>>31);}
int main(int ac,char**av){int L=atoi(av[1]);
  // state of a word w: K = W(w) seen from the midge frames. Paired iff K = identity. Words grow at the end; K' = M^-1 K W with x->... as maps
  // positions: a wing starting in slot i is at Wtot[i]; its proper slot is Mtot[i]. K maps proper slot -> actual slot.
  vector<vector<array<u8,0>>> dummy;struct S{P24 K;P48 C;u8 last;};
  typedef pair<P24,P48> KC;struct HS{size_t operator()(const P24&p)const{return h24(p.data());}};
  auto step=[&](const P24&K,const Mv&m){P24 r;for(int i=0;i<24;i++)r[m.M[i]]=m.W[K[i]];return r;};
  auto cst=[&](const P48&C,const Mv&m){P48 r;for(int i=0;i<48;i++)r[i]=m.C[C[i]];return r;};
  P24 id;P48 ic;iota(id.begin(),id.end(),0);iota(ic.begin(),ic.end(),0);
  // forward half: words starting with a wide turn. stored K, C, length
  struct R{P24 K;P48 C;u8 len,last;};vector<R> lay{{id,ic,0,255}},all;
  auto okm=[&](int last,int j){if(last==255)return true;const Mv&a=Q.mv[last],&b=Q.mv[j];if(a.ax!=b.ax)return true;/* same axis: fixed order, no repeats */return last<j&&!(a.side==b.side&&a.wide==b.wide);};
  for(int d=1;d<=L;d++){vector<R> nx;for(auto&r:lay)for(int j=0;j<24;j++){if(d==1&&!Q.mv[j].wide)continue;if(!okm(r.last,j))continue;nx.push_back({step(r.K,Q.mv[j]),cst(r.C,Q.mv[j]),(u8)d,(u8)j});}
    // drop repeats of (K,C)
    sort(nx.begin(),nx.end(),[](const R&a,const R&b){int z=memcmp(&a.K,&b.K,24);if(!z)z=memcmp(&a.C,&b.C,48);return z<0||(z==0&&a.last<b.last);});
    fprintf(stderr,"half %d: %zu\n",d,nx.size());all.insert(all.end(),nx.begin(),nx.end());lay.swap(nx);}
  // whole word = a then reverse-inverse of b: both must reach the same (K) from the two ends.
  // For word a.b^-1: K(a)=K(b) as words from identity. centres: C = C(b)^-1 after C(a)
  sort(all.begin(),all.end(),[](const R&a,const R&b){int z=memcmp(&a.K,&b.K,24);return z<0||(z==0&&a.len<b.len);});
  map<P48,u8> mac;size_t pairs=0;
  for(size_t i=0;i<all.size();){size_t j=i;while(j<all.size()&&all[j].K==all[i].K)j++;
    if(all[i].K==id){for(size_t a=i;a<j;a++)if(Q.mv[all[a].last].wide){auto it=mac.emplace(all[a].C,all[a].len).first;it->second=min(it->second,all[a].len);}}
    else if(j-i<=20000)for(size_t a=i;a<j;a++)for(size_t b=i;b<j;b++){if(a==b)continue;pairs++;P48 c;P48 bi;for(int z=0;z<48;z++)bi[all[b].C[z]]=z;for(int z=0;z<48;z++)c[z]=bi[all[a].C[z]];u8 l=all[a].len+all[b].len;auto it=mac.emplace(c,l).first;it->second=min(it->second,l);}
    else fprintf(stderr,"big class %zu\n",j-i);
    i=j;}
  map<int,int> h;for(auto&[c,l]:mac)h[l]++;printf("pairs %zu macros %zu:",pairs,mac.size());for(auto&[l,n]:h)printf(" %d:%d",l,n);puts("");
  FILE*f=fopen(av[2],"wb");for(auto&[c,l]:mac){fwrite(c.data(),1,48,f);fwrite(&l,1,1,f);}fclose(f);}
