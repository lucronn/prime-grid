#pragma once
#include "gfn_discovery_direct_carry.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define EXIT_STEP __host__ __device__ __forceinline__
#else
#define EXIT_STEP inline
#endif

namespace direct_exit {
using direct::First;
using direct::Projection;
using direct::S;
using direct::U;
constexpr U threads = 256, payload = threads-2, fields = 11;
constexpr U size = 1u<<21, pitch = 4096;
constexpr U blocks = (size+payload-1)/payload;

struct alignas(16) Four { S a, b, c, d; };
struct alignas(8) Two { S e, f; };
struct Shared {
    Four first[threads];
    Two last[threads];
    S h[threads];
};
static_assert(sizeof(Shared)==7168 && blocks==8257);

template<U Size=size, U Pitch=pitch>
struct Layout {
    static_assert((Size&(Size-1))==0 && Size%Pitch==0 && Pitch%32==0);
    static constexpr U plane = Size/Pitch*32;

    EXIT_STEP static U source(U i) {
        const U tile = (i%Pitch)/32;
        return tile*fields*plane+(i/Pitch)*32+i%32;
    }

    template<int A>
    EXIT_STEP static First load(const U* input, const uint8_t* parity, U i, Shared& state, U lane) {
        const auto x = direct::recover<A>(input+source(i),plane,parity,i);
        const S* f = x.sent;
        state.first[lane] = {f[0],f[1],f[2],f[3]};
        state.last[lane] = {f[4],f[5]};
        return x;
    }

    template<int A>
    EXIT_STEP static Projection project(const First& x, const uint16_t* draws,
                                        U i, Shared& state, U lane) {
        const Four a = state.first[lane-1];
        const Two b = state.last[lane-1];
        S previous[] = {a.a,a.b,a.c,a.d,b.e,b.f};
        if (!i) {
            #pragma unroll
            for (int j=0; j<6; ++j) previous[j] = -previous[j];
        }
        const auto y = direct::project<A>(x,previous,draws[i]);
        state.h[lane] = y.h;
        return y;
    }

    template<int A>
    EXIT_STEP static void finish(Projection& y, U* output, uint8_t* next, U i, const Shared& state, U lane) {
        const S h = state.h[lane-1];
        next[i] = direct::emit<A>(y,i ? h : -h,output+i,Size);
    }
};

#if defined(__CUDACC__) || defined(__CUDA__)
template<int A>
__global__ void __launch_bounds__(threads,2) carry(
        const U* __restrict__ input, const uint16_t* __restrict__ draws, U* __restrict__ output, const uint8_t* parity, uint8_t* next) {
    static_assert(A==1 || A==3);
    __shared__ Shared state;
    const U lane = threadIdx.x;
    const U pos = blockIdx.x*payload+lane-2;
    const U i = pos&(size-1);
    const auto x = Layout<>::load<A>(input,parity,i,state,lane);
    __syncthreads();
    Projection y;
    if (lane) y = Layout<>::project<A>(x,draws,i,state,lane);
    __syncthreads();
    if (lane>=2 && pos<size) Layout<>::finish<A>(y,output,next,i,state,lane);
}
#endif
} // namespace direct_exit
#undef EXIT_STEP
