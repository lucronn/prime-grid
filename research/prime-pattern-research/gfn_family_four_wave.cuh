#pragma once
#include "gfn_family_four_gate.cuh"
#include "gfn_family_four_ops.cuh"

namespace four_wave {
using namespace progression;
constexpr U side = 2675, buckets = 1024, end = 4095;
constexpr U seeds = 82, left = 77, slots = 1002;
constexpr U left_transforms = 358, right_transforms = 341;

struct Plan {
    U prime[seeds], stops[6], steps[1672], transform[left_transforms+right_transforms];
    U terms[2*side], x[side], y[side];
};
static_assert(sizeof(Plan)==52636);

struct Hit { W t; U row, column; };
struct Output { unsigned long long hits, checks, errors; };

__device__ __forceinline__ Big fourth(Big v) {
    const Big z = v*v;
    return z*z;
}

__device__ __forceinline__ Digits canonical(const Position& p, Digits z) {
    const Big v = z.value();
    return Digits(v>=p.q ? v-p.q : v);
}

// The frozen Position constructor takes 4*t, but reciprocal uses t directly
// in the congruence (t*2^24+1) mod seed. This works for composite q as well.
__device__ __forceinline__ Digits inverse_seed(const Position& p, W t, U seed) {
    return p.multiply(Digits(p.reciprocal(t,seed)),p.scale);
}

struct Table {
    Digits cache[slots], factor[2];
    U high[left_transforms], inverse[4];
    U head[buckets], bitmap[buckets], link[side];

    __device__ void insert(U i, U value) {
        const U h = value>>22;
        atomicOr(bitmap+h,1u<<((value>>17)&31));
        const U prior = atomicExch(head+h,i);
        link[i] = ((value>>2)<<12) | prior;
    }

    __device__ U key(const Position& p, U code, Digits* audit) const {
        const Digits raw = cache[code&1023], packed = cache[(code>>10)&1023];
        const U top = high[code>>20];
        if (audit) {
            const Big u = Big(top)<<96 | Big(packed.c)<<64 | W(packed.b)<<32 | packed.a;
            *audit = p.multiply(raw,Digits(u*p.q));
        }
        const Big x = raw.value();
        return tag(U(x),U(x>>32),U(x>>64),packed.a,packed.b,packed.c,top);
    }

    __device__ void probe(const Position& p, const Plan& plan, U scale, U j, U r,
                          Output* out, Hit* hits, U capacity) const {
        // The six-term tag may lose a carry and the link rounds down to
        // a multiple of four. Visit both ends of the cyclic interval.
        const U lo = r-12, first = lo>>22, last = r>>22;
        const U low = 1u<<((lo>>17)&31), high_bit = 1u<<((r>>17)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U h = pass ? first : last;
            const U bits = pass ? low : high_bit | (first==last ? low : 0u);
            if (!(bitmap[h]&bits)) continue;
            U visited = 0;
            for (U i=head[h]; i!=end; i=link[i]&end) {
                if (i>=side || ++visited>side) {
                    atomicAdd(&out->errors,1ULL);
                    return;
                }
                const U saved = (h<<22) | ((link[i]>>12)<<2);
                if (r-saved>12) continue;
                atomicAdd(&out->checks,1ULL);
                if (!confirm(p,scale*fourth(plan.x[i]),fourth(plan.y[j]))) continue;
                const auto at = atomicAdd(&out->hits,1ULL);
                if (at<capacity) hits[at] = {W(p.q>>24),i,j};
                else atomicAdd(&out->errors,1ULL);
            }
        }
    }
};
static_assert(sizeof(Table)==32388);

// Pass scale 4 for the published census or 20 for the synthetic high bands.
// One block owns each t. When sample matches t, copy out all 5,350 keys.
template<U Threads>
__global__ void __launch_bounds__(Threads,2) screen(
        const W* positions, const Plan* data, U scale, Output* out, Hit* hits,
        U capacity, W sample, Digits* audit) {
    __shared__ Table table;
#ifdef FOUR_WAVE_SERIAL
    constexpr U lane = 0, stride = 1;
#else
    const U lane = threadIdx.x;
    constexpr U stride = Threads;
#endif
    const Plan& plan = *data;
    const W t = positions[blockIdx.x];
    const Position p(4*t);
    if (!lane) {
        const Big inv = inverse128(p.q);
        #pragma unroll
        for (U i=0; i<4; ++i) table.inverse[i] = U(inv>>(32*i));
    }
    for (U i=lane; i<buckets; i+=stride) {
        table.head[i] = end;
        table.bitmap[i] = 0;
    }
    for (U i=lane; i<seeds+left; i+=stride) {
        const bool reverse = i>=seeds;
        const U base = plan.prime[reverse ? i-seeds : i];
        Digits z;
        if (reverse) {
            z = inverse_seed(p,t,base);
        } else {
            const Big v = fourth(base);
            z = p.multiply(Digits(v*v),p.scale);
        }
        // Starting at seed^8 saves three squares. Retain 4^N and 5^N
        // on the forward ladders for 2 and 5 respectively.
        #pragma unroll 1
        for (U step=reverse ? 0 : 3; step<23; ++step) {
            z = inverse_gate::square(z,p.modulus,0);
            if (i<2 && step==21-i) table.factor[i] = canonical(p,z);
        }
        table.cache[i] = canonical(p,z);
    }
    __syncthreads();
    if (!lane) {
        table.cache[159] = scale==4 ? table.factor[0]
                                   : p.multiply(table.factor[0],table.factor[1]);
    }
    const U* words = table.inverse;
    const Big inv = Big(words[3])<<96 | Big(words[2])<<64 | W(words[1])<<32 | words[0];
    const bool sample_keys = t==sample;
    U first = 0;
    #pragma unroll
    for (U axis=0; axis<2; ++axis) {
        #pragma unroll
        for (U level=0; level<3; ++level) {
            const U stop = plan.stops[3*axis+level];
            for (U i=first+lane; i<stop; i+=stride) {
                const U op = plan.steps[i];
                table.cache[op>>20] = p.multiply(table.cache[op&1023],
                                                table.cache[(op>>10)&1023]);
            }
            __syncthreads();
            first = stop;
        }

        const U n = axis ? right_transforms : left_transforms;
        for (U i=lane; i<n; i+=stride) {
            const U op = plan.transform[axis*left_transforms+i];
            const Big v = inv*table.cache[op&1023].value();
            Digits packed;
            packed.a = U(v); packed.b = U(v>>32); packed.c = U(v>>64);
            table.cache[op>>10] = packed;
            table.high[i] = U(v>>96);
        }
        __syncthreads();
        for (U i=lane; i<side; i+=stride) {
            const U rank = axis*side+i;
            const U value = table.key(p,plan.terms[rank],sample_keys ? audit+rank : nullptr);
            if (axis==0) table.insert(i,value);
            else table.probe(p,plan,scale,i,0u-value,out,hits,capacity);
        }
        // Both the complete lookup chains and the last reads of the left
        // product slots must be visible before the right wave can start.
        if (axis==0) __syncthreads();
    }
}
} // namespace four_wave
