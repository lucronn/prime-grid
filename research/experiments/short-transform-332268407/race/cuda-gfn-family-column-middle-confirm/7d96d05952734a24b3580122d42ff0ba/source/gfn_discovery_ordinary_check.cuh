// Included after the compact kernel setup. Use independent unscaled
// arithmetic from the original witness for both complete block endpoints.
#pragma once
#include "gfn_discovery_ordinary_ntt.cuh"
#include "gfn_discovery_ordinary_carry.cuh"
#include "gfn_discovery_ordinary_compare.h"

namespace ordinary_check {
using Word = unsigned;

inline void advance(Word* data, ordinary_carry::I* scratch, int offset, int count, bool mixed) {
    for (int i=0; i<count; ++i) {
        // Read the bits directly, independently of the timed launch schedule.
        const Word a = mixed && exponent_bits[offset+i]=='1' ? 3 : 1;
        ordinary_ntt::square(data);
        ordinary_carry::decompose<<<ordinary_constants::length/256,256>>>(data,scratch,a);
        parity_segment::checked(cudaGetLastError());
        ordinary_carry::assemble<<<ordinary_constants::length/256,256>>>(scratch,data);
        parity_segment::checked(cudaGetLastError());
    }
}

inline void compare_image(const Word* compact, const uint8_t* parity, const Word* data) {
    constexpr int n = ordinary_constants::length;
    std::vector<Word> input(11*n), raw(12*n);
    std::vector<uint8_t> bits(n);
    parity_segment::checked(cudaMemcpy(input.data(),compact,input.size()*sizeof(Word),cudaMemcpyDeviceToHost));
    parity_segment::checked(cudaMemcpy(bits.data(),parity,n,cudaMemcpyDeviceToHost));
    parity_segment::checked(cudaMemcpy(raw.data(),data,raw.size()*sizeof(Word),cudaMemcpyDeviceToHost));
    ordinary_compare::check(input.data(),bits.data(),raw.data());
}

inline void run() {
    constexpr int n = ordinary_constants::length;
    static_assert(n==parity_transform::size && n==2097152);
    std::printf("ORDINARY START %d 12 %d\n",ordinary_constants::multiplier,n);
    ordinary_ntt::init();
    Word* warm = allocate<Word>(12*n);
    Word* data = allocate<Word>(12*n);
    auto* scratch = allocate<ordinary_carry::I>(ordinary_carry::stride*n);
    constexpr size_t size = 12*n*sizeof(Word);
    parity_segment::checked(cudaMemset(warm,0,size));
    const Word three = 3;
    for (int j=0; j<12; ++j)
        parity_segment::checked(cudaMemcpy(warm+j*n,&three,sizeof(Word),cudaMemcpyHostToDevice));
    advance(warm,scratch,1,28,true);
    for (int phase=0; phase<2; ++phase)
        compare_image(start[phase],start_bits[phase],warm);
    std::puts("ORDINARY WARM 28 2");
    for (int phase=0; phase<2; ++phase) {
        parity_segment::checked(cudaMemcpy(data,warm,size,cudaMemcpyDeviceToDevice));
        const int count = phase ? 384 : 396;
        advance(data,scratch,29,count,phase==0);
        const auto& expected = arms[2*phase];
        compare_image(expected.input,expected.parity,data);
        int triples = 0;
        if (!phase)
            for (int i=29; i<29+count; ++i) triples += exponent_bits[i]=='1';
        std::printf("ORDINARY MATCH %d %d %d\n",phase,count,triples);
    }
    parity_segment::checked(cudaFree(scratch));
    parity_segment::checked(cudaFree(data));
    parity_segment::checked(cudaFree(warm));
    ordinary_ntt::release();
    std::puts("ORDINARY END 808 4");
}
} // namespace ordinary_check
