#include "../../../../../eff-prime-search/quartet_lazy_validate.cpp"
#include <vector>
#include <cassert>
#include <chrono>
using namespace quartet_equivalence;
using Fields=std::vector<uint32_t>;
void put(Fields& dst, const Basis& basis, uint64_t i, Integer x) {
    for(int f=0; f<6; ++f) {
        Integer p=basis.prime[f];
        dst[i+f*length]=(x%p+p)%p;
    }
}
int main() {
    using Clock=std::chrono::steady_clock;
    Fields a(6*length), b(6*length);
    std::vector<uint8_t> parity(length);
    auto valid=[&] {return verify_equivalent(a.data(),b.data(),parity.data());};
    const int c[]={1,0,-1,1,-1,-1,0,0,1};
    Integer pattern[]={radix/2-1,3,-radix/2+5,0,0,1,-1,-4};
    for(int sign:{1,-1,0}) {
        for(uint64_t i=0; i<length; ++i) {
            int in=i==0 ? sign : c[i%8];
            int out=i==length-1 ? -sign : c[i%8+1];
            Integer y=pattern[i%8];
            Integer x=y+out*radix-in;
            put(a,original,i,x);
            put(b,lazy,i,y);
            parity[i]=unsigned(y)&1;
        }
        auto start=Clock::now();
        bool ok=valid();
        std::printf("wrap=%d ok=%d secs=%.5f\n",sign,ok,std::chrono::duration<double>(Clock::now()-start).count());
        assert(ok);
        put(a,original,length-1,pattern[7]+(sign?0:1)*radix-c[7]);
        assert(!valid());
    }
    for (const auto& basis: {original,lazy}) {
        for (int s: {-1,1}) {
            Integer x=s*basis.bound, actual;
            put(a,basis,0,x);
            auto check=[&] {return basis.bound==original.bound ? decode<original>(a.data(),actual) : decode<lazy>(a.data(),actual);};
            assert(check() && actual==x);
            for(int j=0; j<6; ++j) {
                a[j*length]^=1;
                assert(!check());
                a[j*length]^=1;
                a[j*length]+=basis.prime[j];
                assert(!check());
                a[j*length]-=basis.prime[j];
            }
            put(a,basis,0,x+s);
            assert(!check());
        }
    }
    put(a,original,0,0); put(b,lazy,0,0);
    for(int p:{1,2,255}) { parity[0]=p; assert(!valid()); }
    parity[0]=0; put(a,original,0,2); assert(!valid());
    put(a,original,0,0); put(a,original,1,3); assert(!valid());
    puts("PASS signed limits, single-field corruptions, parity, closure and carry");
}
