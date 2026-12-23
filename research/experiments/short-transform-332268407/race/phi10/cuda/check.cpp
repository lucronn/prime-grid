// Replay a complete square with the same lane permutations as the GPU.
// The input is a dense arithmetic progression, giving an independent
// closed form for every coefficient before and after reduction.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
#define __device__
#define __forceinline__ inline
using std::min;
struct uint2 {uint32_t x,y;};
uint2 make_uint2(uint32_t x, uint32_t y) { return {x,y}; }
uint32_t __umulhi(uint32_t a, uint32_t b) { return (uint64_t(a)*b)>>32; }
#include "arithmetic.cuh"

namespace transform {
template<int From, int To, int Columns, int Threads>
void transpose(U (&a)[Threads][16]) {
    U temporary[Threads*16];
    for (int lane=0; lane<Threads; ++lane)
        for (int i=0; i<16; ++i) temporary[slot<From,Columns>(lane,i)] = a[lane][i];
    for (int lane=0; lane<Threads; ++lane)
        for (int i=0; i<16; ++i) a[lane][i] = temporary[slot<To,Columns>(lane,i)];
}

template<bool Inverse,class Field>
void columns(U* data,Field f,Coefficients weights,const typename Field::Root* w) {
    U a[512][16];
    for (int block=0;block<512;++block) {
        for (int lane=0;lane<512;++lane) {
            int pos = address(block,lane);
            for (int i=0; i<16; ++i) a[lane][i]=data[pos+i*pitch];
            if constexpr (Inverse) upper<true>(a[lane],f,w,lane);
            else twist<false>(a[lane],pos,f.q,weights);
        }
        if constexpr (Inverse) {
            transpose<1,16,8>(a);
            for (auto& x : a) run<4,true,1>(x,f,w,1);
            transpose<16,64,8>(a);
        } else {
            transpose<64,16,8>(a);
            for (auto& x : a) run<4,false,1>(x,f,w,1);
            transpose<16,1,8>(a);
        }
        for (int lane=0;lane<512;++lane) {
            int pos = address(block,lane);
            if constexpr (Inverse) twist<true>(a[lane],pos,f.q,weights);
            else upper<false>(a[lane],f,w,lane);
            for (int i=0; i<16; ++i) data[pos+i*pitch]=a[lane][i];
        }
    }
}

template<class Field>
void middle(U* data,Field f,const typename Field::Root* w) {
    U a[256][16];
    for (int block=0;block<1024;++block) {
        int row = 256+row_index(block);
        U* base = data+physical(block)*width;
        for (int lane=0;lane<256;++lane) {
            for (int i=0; i<16; ++i) a[lane][i]=base[lane+256*i];
            run<4,false,256>(a[lane],f,w,row);
        }
        transpose<256,16,1>(a);
        for (int lane=0;lane<256;++lane)
            run<4,false,4096>(a[lane],f,w,row*16+lane/16);
        transpose<16,1,1>(a);
        for (int lane=0;lane<256;++lane)
            center(a[lane],f,w,row,lane);
        transpose<1,16,1>(a);
        for (int lane=0;lane<256;++lane)
            run<4,true,4096>(a[lane],f,w,row*16+lane/16);
        transpose<16,256,1>(a);
        for (int lane=0;lane<256;++lane) {
            run<4,true,256>(a[lane],f,w,row);
            for (int i=0; i<16; ++i) base[lane+256*i]=a[lane][i];
        }
    }
}

// C_k = sum (a+bi)(a+b(k-i)) with 0<=i,k-i<size.
struct Series {
    W a,b,q;

    static __int128 squares(W n) { return __int128(n)*(n+1)*(2*n+1)/6; }

    W operator()(int k) const {
        if (k >= 2*size-1) return 0;
        const W lo=std::max(0,k-size+1), hi=std::min(size-1,k);
        const W n=hi+1-lo;
        const W product=(__int128(k)*n*(lo+hi)/2 - (squares(hi)-squares(lo)+lo*lo))%q;
        return (n*a%q*((a+k*b)%q)+b*b%q*product)%q;
    }
};

template<class Field>
void test(int field) {
    const U q=primes[field];
    const Coefficients weights=constants(q,fifths[field]);
    const Field f(q);
    const Series s{q-1,q/2+78891,q};
    std::vector<typename Field::Root> w(length);
    prepare<Field>(w.data(),field);
    std::vector<U> x(size);
    for (int i=0; i<size; ++i) x[i]=(s.a+s.b*i)%q;
    columns<false>(x.data(),f,weights,w.data());
    middle(x.data(),f,w.data());
    columns<true>(x.data(),f,weights,w.data());
    for (int i=0; i<size; ++i) {
        const W top = s(4*degree+i%degree);
        const W c = s(i)+2*W(q)-s(i+5*degree)+((i/degree)&1 ? top : -top);
        if (x[i]>=q || W(x[i])*128%q!=c*5%q) {
            std::fprintf(stderr,"field %d at %d: %lu vs %lu\n",field,i,
                         (unsigned long)(W(x[i])*128%q),(unsigned long)(c*5%q));
            throw std::runtime_error("bad signed reduction");
        }
    }
}
}

int main() {
    for (int field=0;field<transform::fields;++field) {
        transform::test<transform::Compressed>(field);
        transform::test<transform::Shoup>(field);
        std::printf("PASS %u %d\n",transform::primes[field],transform::size);
        std::fflush(stdout);
    }
}
