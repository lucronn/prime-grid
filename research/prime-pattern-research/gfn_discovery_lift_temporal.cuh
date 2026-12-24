#pragma once
#include "gfn_discovery_lift_column.cuh"

#if defined(__CUDA__) || defined(__CUDACC__)
#define TIME_INLINE __device__ __forceinline__
#else
#define TIME_INLINE inline
#endif

namespace temporal {
using namespace q_column;

struct alignas(16) Input {
    U before;
    S lift;
    S carry;
    S previous;
};

struct alignas(16) Factors {
    S here;
    S carry;
    S previous;
    S diagonal;
};

struct alignas(8) Weights {
    S first;
    S second;
};

// q = 1 modulo 2^16, so 2-q is the inverse of q modulo 2^32.
template<bool FullRange=false>
TIME_INLINE S reduce(I value, S q) {
    const S low = S(U(value)*(U(2)-U(q)));
    const S high = S(value >> 32);
    // A full-range eight-product sum needs the high word shifted by a
    // multiple of q before the final signed subtraction.
    return (FullRange ? biased(high,q) : high)-S((I(low)*q) >> 32);
}

TIME_INLINE I accumulate(I total, S x, S weight) {
#if defined(__CUDA_ARCH__) && defined(TEMPORAL_FUSED)
    asm("mad.wide.s32 %0, %1, %2, %0;" : "+l"(total) : "r"(x), "r"(weight));
    return total;
#else
    return total+I(x)*weight;
#endif
}

template<int Checks, int Tiles>
TIME_INLINE void carry_line(const Input* input, const Factors* factors,
                            const Weights* weights, S* out, I* sums,
                            S q, int group, int thread) {
    const int warp = thread/32;
    const int quarter = (thread%32)/8;
    const int row = group%8+32*(group/8)+8*(warp/4)+128*quarter;
    const int column = 8*(warp%4)+thread%8;
    const Factors f = factors[quarter];
    I first = 0, second = 0;
    #pragma unroll
    for (int tile=0; tile<Tiles; ++tile) {
        const int index = (tile*512+row)*32+column;
        const Input data = input[index];
        // Complete the diagonal term of the signed quartic correction.
        const S corrected = S(data.before+U(data.lift)*U(f.diagonal));
        const I numerator = I(corrected)*f.here + I(data.carry)*f.carry
                          + I(data.previous)*f.previous;
        out[index] = reduce(numerator,q);
        if constexpr (Checks > 0) {
            const Weights w = weights[tile];
            first = accumulate(first,data.lift,w.first);
            if constexpr (Checks > 1) second = accumulate(second,data.lift,w.second);
        }
    }
    if constexpr (Checks > 0) sums[32*row+column] = first;
    if constexpr (Checks > 1) sums[16384+32*row+column] = second;
}

template<int Checks, bool Sibling>
TIME_INLINE void merge_eight(const I* sums, const Weights* weights, S* out,
                            S q, int job, int column) {
    constexpr int rows = Sibling ? 2048 : 512;
    I first = 0, second = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const int row = 8*job+i;
        const int index = row*32+column;
        const S value = reduce(sums[index],q);
        if constexpr (Sibling) first += value;
        else first = accumulate(first,value,weights[row].first);
        if constexpr (Checks > 1) {
            const S other = Sibling ? value : reduce(sums[rows*32+index],q);
            second = accumulate(second,other,weights[row].second);
        }
    }
    out[32*job+column] = reduce(first,q);
    if constexpr (Checks > 1) out[rows*4+32*job+column] = reduce<Sibling>(second,q);
}
} // namespace temporal

#if defined(__CUDA__) || defined(__CUDACC__)
template<int Checks, int Tiles>
__global__ void time_sweep(const temporal::Input* __restrict__ input,
                           const temporal::Factors* __restrict__ factors,
                           const temporal::Weights* __restrict__ weights,
                           int32_t* __restrict__ out, int64_t* __restrict__ sums, int32_t q) {
    temporal::carry_line<Checks,Tiles>(input,factors,weights,out,sums,q,blockIdx.x,threadIdx.x);
}

template<int Checks, bool Sibling>
__global__ void time_merge(const int64_t* __restrict__ sums,
                           const temporal::Weights* __restrict__ weights,
                           int32_t* __restrict__ out, int32_t q) {
    temporal::merge_eight<Checks,Sibling>(sums,weights,out,q,blockIdx.x,threadIdx.x);
}

__global__ void time_front(const int32_t* __restrict__ input, int32_t* __restrict__ out,
                           int64_t* __restrict__ sums, const int32_t* __restrict__ weights,
                           const q_column::Root* __restrict__ roots, int32_t q) {
    q_column::packet<2,true>(input,out,sums,weights,roots,q,65536,blockIdx.x,threadIdx.x);
}
#else
extern "C" void time_carry_cpu(const temporal::Input* input, const temporal::Factors* factors,
                               const temporal::Weights* weights, int32_t* out,
                               int64_t* sums, int32_t q) {
    for (int g=0; g<32; ++g)
        for (int i=0; i<512; ++i)
            temporal::carry_line<2,128>(input,factors,weights,out,sums,q,g,i);
}

extern "C" void time_front_cpu(const int32_t* input, int32_t* out, int64_t* sums,
                               const int32_t* weights, const q_column::Root* roots, int32_t q) {
    for (int pair=0; pair<64; ++pair)
        for (int lane=0; lane<512; ++lane)
            q_column::packet<2,true>(input,out,sums,weights,roots,q,65536,pair,lane);
}

extern "C" void time_merge_cpu(const int64_t* sums, const temporal::Weights* weights,
                               int32_t* out, int32_t q, int sibling) {
    for (int job=0; job<(sibling ? 256 : 64); ++job)
        for (int c=0; c<32; ++c) {
            if (sibling) temporal::merge_eight<2,true>(sums,weights,out,q,job,c);
            else temporal::merge_eight<2,false>(sums,weights,out,q,job,c);
        }
}
#endif
namespace temporal {
// S, t*S and b all have the same R^-3 scale. S also has the field input scale.
struct End {
    S here;
    S wrapped;
    S lift;
};

TIME_INLINE End normalize(I sibling, I lift, S root_r, S q) {
    const S here = reduce(sibling,q);
    return {here, reduce(I(here)*root_r,q), reduce(lift,q)};
}

TIME_INLINE I product(const End* data, int destination, int lane) {
    const End& other = data[(destination+31-lane)%32];
    const S weight = lane < destination ? other.here : other.wrapped;
    return I(data[lane].here)*weight;
}

TIME_INLINE S discrepancy(I both, S lift, S factor, S q) {
    return reduce(both*factor-lift,q);
}

#if defined(__CUDA__) || defined(__CUDACC__)
TIME_INLINE I sum_lanes(I x, int delta) {
    const U lo = __shfl_xor_sync(0xffffffffu,U(x),delta);
    const S hi = S(__shfl_xor_sync(0xffffffffu,U(x >> 32),delta));
    return x+(I(hi)*(I(1)<<32)+lo);
}

__global__ void time_normalize(const S* __restrict__ siblings, const S* __restrict__ lifts,
                               End* __restrict__ data, const S* __restrict__ roots, S q) {
    const int job = blockIdx.x;
    const int lane = threadIdx.x;
    const int index = job%32+lane*32;
    const int root = job/32;
    I x = 0, b = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) x += siblings[root*8192+1024*i+index];
    #pragma unroll
    for (int i=0; i<2; ++i) b += lifts[root*2048+1024*i+index];
    #pragma unroll
    for (int d=1; d<32; d*=2) {
        x = sum_lanes(x,d);
        b = sum_lanes(b,d);
    }
    if (lane == 0) data[job] = normalize(x,b,roots[root],q);
}

__global__ void time_decide(const End* __restrict__ data, S* __restrict__ errors, S factor, S q) {
    const int job = blockIdx.x;
    const int lane = threadIdx.x;
    I piece = product(data+(job/32)*32,job%32,lane);
    #pragma unroll
    for (int d=1; d<16; d*=2) piece = sum_lanes(piece,d);
    const S part = reduce(piece,q);
    const S other = S(__shfl_xor_sync(0xffffffffu,U(part),16));
    if (lane == 0) errors[job] = discrepancy(I(part)+other,data[job].lift,factor,q);
}

__global__ void time_vote(const S* errors, U* flag, int checks) {
    const int lane = threadIdx.x;
    U bits = U(errors[lane]);
    if (checks == 2) bits |= U(errors[lane+32]);
    #pragma unroll
    for (int d=1; d<32; d*=2)
        bits |= __shfl_xor_sync(0xffffffffu,bits,d);
    if (lane == 0) *flag = U(bits != 0);
}
#else
extern "C" void time_finish_cpu(const S* siblings, const S* lifts, S* errors,
                                const S* roots, S factor, S q) {
    for (int root=0; root<2; ++root) {
        End data[32];
        for (int c=0; c<32; ++c) {
            I x = 0, b = 0;
            for (int i=0; i<256; ++i) x += siblings[root*8192+i*32+c];
            for (int i=0; i<64; ++i) b += lifts[root*2048+i*32+c];
            data[c] = normalize(x,b,roots[root],q);
        }
        for (int c=0; c<32; ++c) {
            I parts[2] = {};
            for (int i=0; i<32; ++i) parts[i/16] += product(data,c,i);
            const I both = I(reduce(parts[0],q))+reduce(parts[1],q);
            errors[root*32+c] = discrepancy(both,data[c].lift,factor,q);
        }
    }
}
#endif
} // namespace temporal
#undef TIME_INLINE
