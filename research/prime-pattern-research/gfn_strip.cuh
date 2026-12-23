#pragma once

// Include after gfn_tail.cu. External checkpoints retain the original
// canonical six fields. Only internal digits use a Montgomery scale.
#include "gfn_boundary.cuh"
#include "gfn_strip_split.cuh"
#include "gfn_strip_columns.cuh"
#include "gfn_strip_middle.cuh"

namespace gfn_strip {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using gfn_boundary::Digit;
using gfn_boundary::recenter;
constexpr U strip_tiles = 4;
constexpr U height = 512;
constexpr U pitch = 8192;
constexpr U size = height*pitch;
constexpr U scratch_words = height*8;
constexpr U halo_words = height*5;
constexpr U full_mask = 0xffffffffu;
static_assert(size == transform::size && transform::fields == 6);

template<int Width>
__device__ __forceinline__ U row_index(U lane, U round) {
    return lane/Width + 64*round;
}

template<int Width>
__device__ __forceinline__ U location(U column, U lane, U round) {
    return pitch*row_index<Width>(lane,round) + column + lane%Width;
}

// At each sample boundary, enter the scaled transform from the canonical
// digits, or return the unnormalized last inverse to the final CRT carry.
template<bool Inverse>
__global__ void edge(U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[scratch_words];
    const U lane = threadIdx.x;
    const U offset = blockIdx.y*size + blockIdx.x*8;
    const U q = lazy::moduli[blockIdx.y];
    const lazy::Shoup field(q);
    U x[8];
    #pragma unroll
    for (U i=0; i<8; ++i) {
        const U value = src[location<8>(offset,lane,i)];
        x[i] = Inverse ? value : field.product(value,1);
    }
    columns<8,Inverse>(x,q,table+blockIdx.y*lazy::length,scratch,lane);
    #pragma unroll
    for (U i=0; i<8; ++i) dst[location<8>(offset,lane,i)] = x[i];
}

// The narrow prefix is the last two *physical* columns before this
// strip. Even at wrap its inverse is evaluated in unrotated row order.
struct Values {
    U field[6][8];
};

template<int Width>
__device__ __forceinline__ void invert(Values& values, U column, const U* src,
                                        const uint2* table, U* scratch, U lane) {
    #pragma unroll
    for (U f=0; f<6; ++f) {
        U* x = values.field[f];
        if (lane < 64*Width) {
            #pragma unroll
            for (U i=0; i<8; ++i) x[i] = src[f*size+location<Width>(column,lane,i)];
        }
        columns<Width,true>(x,lazy::moduli[f],table+f*lazy::length,scratch,lane);
    }
}

template<U Multiplier>
__device__ __forceinline__ quartet_lazy::Split split_at(const Values& values, U i,
                                                         const uint8_t* parity, U pos) {
    const auto& v = values.field;
    return quartet_lazy::scaled_split<Multiplier>(v[0][i],v[1][i],v[2][i],
                                                  v[3][i],v[4][i],v[5][i],parity,pos);
}

__device__ __forceinline__ void publish(U* halo, U row, const quartet_lazy::Split& parts,
                                        S third_before, S correction) {
    halo[row] = U(parts.second.low);
    halo[height+row] = U(parts.second.low >> 32);
    halo[2*height+row] = U(parts.second.high);
    halo[3*height+row] = U(parts.third);
    halo[4*height+row] = U(third_before+correction);
}

template<int Width>
__device__ __forceinline__ Digit previous_digit(const quartet_lazy::Split& parts) {
    return {__shfl_up_sync(full_mask,parts.second.low,1,Width),
            __shfl_up_sync(full_mask,parts.second.high,1,Width)};
}

template<U Multiplier>
__device__ __forceinline__ void start_strip(const Values& values, const uint8_t* parity,
                                            U* halo, U column, U lane) {
    if (lane >= 128) return;
    #pragma unroll
    for (U i=0; i<8; ++i) {
        const U pos = location<2>(column,lane,i);
        const auto parts = split_at<Multiplier>(values,i,parity,pos);
        const Digit prev = previous_digit<2>(parts);
        const S third = __shfl_up_sync(full_mask,parts.third,1,2);
        if (lane & 1) {
            const Digit first{parts.first.low,parts.first.high};
            const auto centered = recenter(first,prev,pos,quartet_radix::D);
            const U row = (row_index<2>(lane,i) + U(column == pitch-2)) % height;
            publish(halo,row,parts,third,centered.correction);
        }
    }
}

__device__ __forceinline__ Digit carry_digit(const quartet_lazy::Split& parts, U pos, U* halo) {
    const U row = pos/pitch;
    const U column = pos%8;
    Digit prev = previous_digit<8>(parts);
    const S third_one = __shfl_up_sync(full_mask,parts.third,1,8);
    const S third_two = __shfl_up_sync(full_mask,parts.third,2,8);
    S incoming = 0, single = 0;
    if (column == 0) {
        prev.low = I((uint64_t(halo[height+row]) << 32) | halo[row]);
        prev.high = S(halo[2*height+row]);
        incoming = S(halo[4*height+row]);
    }
    if (column == 1) single = S(halo[3*height+row]);
    const Digit first{parts.first.low,parts.first.high};
    const auto center = recenter(first,prev,pos,quartet_radix::D);
    const S correction = __shfl_up_sync(full_mask,center.correction,1,8);
    const S extra = gfn_boundary::adjustment(pos,third_two,correction,incoming,single);

    // The same eight lanes own this row in every tile of the strip.
    // Lanes zero and one must finish reading before lane seven replaces it.
    __syncwarp(full_mask);
    if (column == 7) publish(halo,row,parts,third_one,center.correction);
    return {center.digit.low+extra,center.digit.high};
}

template<U Field>
__device__ __forceinline__ void forward(const Digit* digits, U column, U* dst,
                                         const uint2* table, U* scratch, U lane) {
    constexpr U q = lazy::primes[Field];
    U x[8];
    #pragma unroll
    for (U i=0; i<8; ++i)
        x[i] = gfn_scaled_digit::encode<q,53>(digits[i].low,digits[i].high);
    columns<8,false>(x,q,table+Field*lazy::length,scratch,lane);
    #pragma unroll
    for (U i=0; i<8; ++i) dst[Field*size+location<8>(column,lane,i)] = x[i];
}

template<U Multiplier>
__global__ void __launch_bounds__(512) boundary(const U* __restrict__ src, U* __restrict__ dst,
                                                const uint8_t* __restrict__ parity,
                                                uint8_t* __restrict__ next, const uint2* table) {
    __shared__ U scratch[scratch_words];
    __shared__ U halo[halo_words];
    const U lane = threadIdx.x;
    const U begin = blockIdx.x*8*strip_tiles;
    const U predecessor = (begin+pitch-2)%pitch;
    Values values;
    invert<2>(values,predecessor,src,table,scratch,lane);
    start_strip<Multiplier>(values,parity,halo,predecessor,lane);
    __syncthreads();

    #pragma unroll 1
    for (U col=begin; col<begin+8*strip_tiles; col+=8) {
        invert<8>(values,col,src,table,scratch,lane);
        Digit digits[8];
        #pragma unroll
        for (U i=0; i<8; ++i) {
            const U pos = location<8>(col,lane,i);
            const auto parts = split_at<Multiplier>(values,i,parity,pos);
            digits[i] = carry_digit(parts,pos,halo);
            next[pos] = U(digits[i].low)&1;
        }
        forward<0>(digits,col,dst,table,scratch,lane);
        forward<1>(digits,col,dst,table,scratch,lane);
        forward<2>(digits,col,dst,table,scratch,lane);
        forward<3>(digits,col,dst,table,scratch,lane);
        forward<4>(digits,col,dst,table,scratch,lane);
        forward<5>(digits,col,dst,table,scratch,lane);
    }
}

template<bool ScaledInput, bool ScaledOutput>
void carry(unsigned multiplier, const U* src, U* dst, const uint8_t* parity, uint8_t* next) {
    constexpr U threads = quartet_lazy::threads;
    constexpr U blocks = (size+threads-3)/(threads-2);
    if (multiplier == 1)
        quartet_lazy::scaled_carry<1,ScaledInput,ScaledOutput><<<blocks,threads>>>(src,dst,parity,next);
    else if (multiplier == 3)
        quartet_lazy::scaled_carry<3,ScaledInput,ScaledOutput><<<blocks,threads>>>(src,dst,parity,next);
    else
        throw std::invalid_argument("invalid strip multiplier");
}

template<bool Fuse>
void advance(tail_trial::Reference& engine, uint64_t bits, int count) {
    static_assert(quartet_schedule::witness == 3);
    auto& input = engine.input;
    auto& work = engine.work;
    const uint2* table = engine.table;
    constexpr U blocks = pitch/(8*strip_tiles);
    if constexpr (Fuse)
        edge<false><<<dim3(pitch/8,6),512>>>(work,input,table);
    for (int bit=count-1; bit>=0; --bit) {
        const U multiplier = (bits >> bit)&1 ? 3 : 1;
        auto* parity = engine.parity;
        auto* next = engine.next;
        if constexpr (Fuse) {
            middle<<<dim3(height,6),256>>>(work,table);
            if (bit) {
                if (multiplier == 1)
                    boundary<1><<<blocks,512>>>(work,input,parity,next,table);
                else
                    boundary<3><<<blocks,512>>>(work,input,parity,next,table);
                std::swap(input,work);
            } else {
                edge<true><<<dim3(pitch/8,6),512>>>(work,work,table);
                carry<true,false>(multiplier,work,input,parity,next);
            }
        } else {
            lazy::columns<lazy::Shoup,false><<<dim3(512,6),512>>>(work,input,table);
            tail_trial::middle<2><<<dim3(1024,6),256>>>(work,table);
            lazy::columns<lazy::Shoup,true><<<dim3(512,6),512>>>(work,work,table);
            if (count == 1)
                carry_lazy(work,input,parity,next,multiplier);
            else if (bit == count-1)
                carry<false,true>(multiplier,work,input,parity,next);
            else if (bit)
                carry<true,true>(multiplier,work,input,parity,next);
            else
                carry<true,false>(multiplier,work,input,parity,next);
        }
        std::swap(engine.parity,engine.next);
        transform::check(cudaGetLastError());
    }
}

template<class Kernel>
void report(const char* name, Kernel kernel, int threads) {
    cudaFuncAttributes attrs{};
    transform::check(cudaFuncGetAttributes(&attrs,kernel));
    int active = 0;
    transform::check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,threads,0));
    std::printf("STRIP %s %d %zu %zu %d\n",name,attrs.numRegs,attrs.localSizeBytes,
                attrs.sharedSizeBytes,active);
}
} // namespace gfn_strip
