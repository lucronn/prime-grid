#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
#define __device__
#define __constant__
#define __forceinline__ inline
using std::min;
struct uint2 {uint32_t x,y;};
uint2 make_uint2(uint32_t x,uint32_t y) {return {x,y};}
uint32_t __umulhi(uint32_t a,uint32_t b) {return (uint64_t(a)*b)>>32;}
int __mulhi(int a,int b) {return (int64_t(a)*b)>>32;}

// FIELD_IMPLEMENTATION

int main() {
    using namespace lazy;
    std::vector<U> compressed(length);
    std::vector<uint2> original(length);
    unsigned count=0;
    for (int i=0;i<6;++i) {
        const U p=lazy::primes[i];
        prepare<Compressed>(compressed.data(),i);
        prepare<Shoup>(original.data(),i);
        Compressed f(p);
        Shoup g(p);
        for (int j=0;j<length;++j) {
            U k=compressed[j];
            uint2 full=original[j];
            uint2 recovered=f.recover(k);
            if (full.x!=recovered.x || full.y!=recovered.y)
                throw std::runtime_error("wrong root");
            for (int mode=0;mode<4;++mode) {
                U bound=mode==1 ? 2*p : 4*p;
                U a=(k*2654435761u)%bound, b=bound-1-a;
                if (j<4) { a=j%2 ? 0 : bound-1; b=j<2 ? 0 : bound-1; }
                U x=a,y=b;
                if (mode==0) { f.apply<false>(x,y,k); g.apply<false>(a,b,full); }
                else if (mode==1) { f.apply<true>(x,y,k); g.apply<true>(a,b,full); }
                else { f.square(x,y,k,mode==3); g.square(a,b,full,mode==3); }
                if (a!=x || b!=y || x>=(mode?2:4)*p || y>=(mode?2:4)*p)
                    throw std::runtime_error("different butterfly");
                ++count;
            }
        }
    }
    std::printf("roots %d cases %u\n",6*length,count);
}
