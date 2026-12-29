// Stage 3 for every starting orientation of the middle edges: d3[c][y], c = even orientation (2048), y = places of the 12 low wings.
// Moves: all outer turns, wide half turns. Target: no middle edge flipped, low wings in low slots. Nibble table t3.bin.
#include "s23.h"
int main(int ac,char**av){const int T=4;S3 s;const u32 NY=s.NY;const size_t RW=(NY+63)/64;vector<vector<u64>> cur(2048),nx(2048);vector<u32> cnt(2048,0);vector<vector<u8>> d(2048,vector<u8>((NY+1)/2,0xff));
  for(int c=0;c<2048;c++)cur[c].assign(RW,0),nx[c].assign(RW,0);u32 y0=s.rk(s.low);cur[0][y0>>6]|=1ull<<(y0&63);cnt[0]=1;d[0][y0/2]&=y0&1?0x0f:0xf0;
  auto t0=chrono::steady_clock::now();
  // pull: y solvable in n from c if some turn leads to (c',y') solvable in n-1
  for(int n=1;n<16;n++){atomic<int> ci{0};atomic<u64> tot{0},full{0};vector<u32> nc(2048);vector<thread> th;for(int t=0;t<T;t++)th.emplace_back([&]{for(;;){int c=ci++;if(c>=2048)break;auto&o=nx[c];o=cur[c];if(cnt[c]<NY)for(size_t j=0;j<s.mv.size();j++){int c2=s.cm[j][c];if(!cnt[c2])continue;const u64*p=cur[c2].data();const u32*mp=s.ym[j].data();if(cnt[c2]==NY){fill(o.begin(),o.end(),~0ull);if(NY%64)o[RW-1]=(1ull<<NY%64)-1;break;}
          for(size_t w=0;w<RW;w++){u64 un=~o[w];if(w==RW-1&&NY%64)un&=(1ull<<NY%64)-1;while(un){int b=__builtin_ctzll(un);un&=un-1;u32 q=mp[w*64+b];o[w]|=(p[q>>6]>>(q&63)&1)<<b;}}}
        u32 k=0;for(size_t w=0;w<RW;w++){u64 z=o[w]&~cur[c][w];k+=__builtin_popcountll(o[w]);while(z){int b=__builtin_ctzll(z);z&=z-1;u32 y=w*64+b;d[c][y/2]&=y&1?0x0f|n<<4:0xf0|n;}}nc[c]=k;tot+=k;full+=k==NY;}});for(auto&x:th)x.join();
    swap(cur,nx);cnt=nc;printf("within %d: %llu of %llu, orientations finished %llu  %.0fs\n",n,(unsigned long long)tot.load(),2048ull*NY,(unsigned long long)full.load(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());fflush(stdout);if(tot==2048ull*NY)break;}
  FILE*f=fopen("t3.bin","wb");for(auto&r:d)fwrite(r.data(),1,r.size(),f);fclose(f);}
