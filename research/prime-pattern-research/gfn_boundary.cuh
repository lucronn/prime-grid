#pragma once

#include <stdint.h>

#ifdef __CUDACC__
#include <stdexcept>
#define GFN_BOUNDARY_INLINE __host__ __device__ __forceinline__
#else
#define GFN_BOUNDARY_INLINE inline
#endif

namespace gfn_boundary {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
constexpr U length = 1u << 22;
constexpr U rows = 1024;
constexpr U columns = 4096;
constexpr U width = 8;
constexpr U threads = 512;
static_assert(rows*columns == length && rows*width == threads*16);

GFN_BOUNDARY_INLINE U tile_position(U block, U row) {
    return row*columns + block*width;
}

GFN_BOUNDARY_INLINE U halo_position(U block, U lane, U round) {
    const U row = round*(threads/2) + lane/2;
    return (tile_position(block,row) + (lane & 1u) - 2) & (length-1);
}

GFN_BOUNDARY_INLINE U interior_position(U block, U lane, U round) {
    const U row = round*(threads/width) + lane/width;
    return tile_position(block,row) + lane%width;
}

struct Digit {
    I low;
    S high;
};

struct Center {
    Digit digit;
    S correction;
};

struct Packed {
    U lo, mid;
    S hi;
};

GFN_BOUNDARY_INLINE Center recenter(Digit first, Digit previous, U position, U odd) {
    const I low = first.low + (position ? previous.low : -previous.low);
    const S high = first.high + (position ? previous.high : -previous.high);
    const S rounded = high + S((low + (I(1)<<52)) >> 53);
    const S correction = S(rounded > S(odd/2)) - S(rounded < -S(odd/2));
    return {{low,high-correction*S(odd)},correction};
}

// At a tile's first column both incoming terms cross the same boundary.
GFN_BOUNDARY_INLINE S halo_sum(S third_back_two, S correction_back_one) {
    return third_back_two + correction_back_one;
}

GFN_BOUNDARY_INLINE S adjustment(U position, S third_back_two, S previous_correction,
                                 S pair_sum, S halo_third) {
    const U column = position%width;
    if (column == 0) return position ? pair_sum : -pair_sum;
    if (column == 1) return previous_correction + (position == 1 ? -halo_third : halo_third);
    return third_back_two + previous_correction;
}

GFN_BOUNDARY_INLINE Packed pack(Digit digit, S adjust) {
    const I low = digit.low + adjust;
    const S high = digit.high + S(low >> 53);
    return {U(low), (U(low >> 32) & 0x1fffffu) | (U(high) << 21), high >> 11};
}

GFN_BOUNDARY_INLINE U pack_high(S a, S b) {
    return (U(a) & 0xffffu) | (U(b) << 16);
}

GFN_BOUNDARY_INLINE S unpack_high(U pair, U index) {
    const U bits = (pair >> (16*(index & 1))) & 0xffffu;
    return S(bits ^ 0x8000u) - 32768;
}

#ifdef __CUDACC__
// Include after gfn_tail.cu so these are the original full-table kernels.
static_assert(length == quartet_lazy::N && length == transform::size);
static_assert(transform::fields == 6 && lazy::length == length/2);
constexpr U full_warp = 0xffffffffu;

// Two adjacent lanes reconstruct the inputs immediately before one tile.
// Store v[-1], w[-1], w[-2]+correction[-1] in five 32-bit planes.
template<U Multiplier>
__device__ __forceinline__ void prepare_halos(const U* inverse, const uint8_t* parity, U* scratch) {
    const U lane = threadIdx.x;
    #pragma unroll 1
    for (U round=0; round<4; ++round) {
        const U row = round*(threads/2) + lane/2;
        const U pos = halo_position(blockIdx.x,lane,round);
        const auto parts = quartet_lazy::split<Multiplier>(inverse,parity,pos);
        const I low = __shfl_up_sync(full_warp,parts.second.low,1,2);
        const S high = __shfl_up_sync(full_warp,parts.second.high,1,2);
        const S third = __shfl_up_sync(full_warp,parts.third,1,2);
        if (lane & 1) {
            const Digit first{parts.first.low,parts.first.high};
            const Center center = recenter(first,{low,high},pos,quartet_radix::D);
            scratch[row] = U(parts.second.low);
            scratch[rows+row] = U(parts.second.low >> 32);
            scratch[2*rows+row] = U(parts.second.high);
            scratch[3*rows+row] = U(parts.third);
            scratch[4*rows+row] = U(halo_sum(third,center.correction));
        }
    }
}

template<U Multiplier>
__device__ __forceinline__ Packed carry_digit(const U* inverse, const uint8_t* parity,
                                             const U* scratch, U pos) {
    const auto parts = quartet_lazy::split<Multiplier>(inverse,parity,pos);
    Digit previous{
        __shfl_up_sync(full_warp,parts.second.low,1,width),
        __shfl_up_sync(full_warp,parts.second.high,1,width)
    };
    const S third = __shfl_up_sync(full_warp,parts.third,2,width);
    const U row = pos/columns;
    S pair_sum = 0, halo_third = 0;
    if (pos%width == 0) {
        previous.low = I((uint64_t(scratch[rows+row]) << 32) | scratch[row]);
        previous.high = S(scratch[2*rows+row]);
        pair_sum = S(scratch[4*rows+row]);
    }
    if (pos%width == 1) halo_third = S(scratch[3*rows+row]);
    const Digit first{parts.first.low,parts.first.high};
    const Center center = recenter(first,previous,pos,quartet_radix::D);
    const S correction = __shfl_up_sync(full_warp,center.correction,1,width);
    return pack(center.digit,adjustment(pos,third,correction,pair_sum,halo_third));
}

struct Digits {
    U lo[16], mid[16], high[8];
};

template<U Field>
__device__ __forceinline__ void forward_field(const Digits& digits, U* forward,
                                              const uint2* table, U* scratch) {
    constexpr U q = lazy::primes[Field];
    const U lane = threadIdx.x;
    const auto* w = table + Field*lazy::length;
    const lazy::Shoup field(q);
    U x[16];
    #pragma unroll
    for (U i=0; i<16; ++i) {
        const S hi = unpack_high(digits.high[i/2],i);
        x[i] = quartet_lazy::residue<q>(digits.lo[i],digits.mid[i],hi);
    }
    lazy::run<2,false,1>(x,field,w,1);
    // Each reorder starts with a block barrier, including the first one
    // after all halo reads and the first one after a field change.
    transform::reorder<64,16,8>(x,scratch,lane);
    lazy::run<4,false,4>(x,field,w,4+lane/128);
    transform::reorder<16,1,8>(x,scratch,lane);
    lazy::run<4,false,64>(x,field,w,64+lane/8);
    #pragma unroll
    for (U i=0; i<16; ++i)
        forward[Field*length+interior_position(blockIdx.x,lane,i)] = x[i];
}

template<U Multiplier>
__global__ void __launch_bounds__(threads) carry_forward(const U* __restrict__ inverse,
                                                        U* __restrict__ forward,
                                                        const uint8_t* __restrict__ parity,
                                                        uint8_t* __restrict__ next,
                                                        const uint2* __restrict__ table) {
    __shared__ U scratch[rows*width];
    prepare_halos<Multiplier>(inverse,parity,scratch);
    __syncthreads();

    Digits digits;
    #pragma unroll
    for (U i=0; i<16; i+=2) {
        const U a = interior_position(blockIdx.x,threadIdx.x,i);
        const U b = interior_position(blockIdx.x,threadIdx.x,i+1);
        const Packed first = carry_digit<Multiplier>(inverse,parity,scratch,a);
        const Packed second = carry_digit<Multiplier>(inverse,parity,scratch,b);
        next[a] = first.lo & 1;
        next[b] = second.lo & 1;
        digits.lo[i] = first.lo;
        digits.lo[i+1] = second.lo;
        digits.mid[i] = first.mid;
        digits.mid[i+1] = second.mid;
        digits.high[i/2] = pack_high(first.hi,second.hi);
    }
    forward_field<0>(digits,forward,table,scratch);
    forward_field<1>(digits,forward,table,scratch);
    forward_field<2>(digits,forward,table,scratch);
    forward_field<3>(digits,forward,table,scratch);
    forward_field<4>(digits,forward,table,scratch);
    forward_field<5>(digits,forward,table,scratch);
}

inline void launch(const U* inverse, U* forward, const uint8_t* parity, uint8_t* next,
                   const uint2* table, unsigned multiplier) {
    constexpr U blocks = columns/width;
    switch (multiplier) {
    case 1: carry_forward<1><<<blocks,threads>>>(inverse,forward,parity,next,table); break;
    case 3: carry_forward<3><<<blocks,threads>>>(inverse,forward,parity,next,table); break;
    case 5: carry_forward<5><<<blocks,threads>>>(inverse,forward,parity,next,table); break;
    default: throw std::invalid_argument("unsupported fused boundary multiplier");
    }
}
#endif
} // namespace gfn_boundary

#undef GFN_BOUNDARY_INLINE
