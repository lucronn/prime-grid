// Unscaled radix-C arithmetic for the independent square. Each coefficient
// splits into three signed digits before the two negacyclic delays.
#pragma once

#include "gfn_discovery_ordinary_constants.h"
#include <cstdint>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define ORDINARY_TABLE static __device__ __constant__
#define ORDINARY_BODY __device__ __forceinline__
#define ORDINARY_UNROLL _Pragma("unroll")
#else
#define ORDINARY_TABLE inline constexpr
#define ORDINARY_BODY inline
#define ORDINARY_UNROLL
#endif

namespace ordinary_carry {
using I = long long;
using U = unsigned;
static_assert(sizeof(I)==8 && sizeof(U)==4 && (-1LL >> 1)==-1);
constexpr int limbs = 6;
constexpr int stride = 2*limbs+1;

struct Field {
    U q, inverse, reciprocal;
    U powers[limbs];
};

struct Weight {
    U low[limbs], middle[limbs];
    I high;
    U low_fraction[2], middle_fraction[2];
};

#include "gfn_discovery_ordinary_weights.h"
#undef ORDINARY_TABLE

// Two 20-bit halves avoid forming a product wider than 64 bits.
// The estimates choose only the representative. Every adjustment below
// uses the exact radix and propagates its companion to the next digit.
struct Projection {
    I top = 0, bottom = 0;

    ORDINARY_BODY void add(I value, const U* weight) {
        top += value*weight[0];
        bottom += value*weight[1];
    }

    ORDINARY_BODY I rounded() const {
        return (top+(bottom>>20)+(1LL<<19))>>20;
    }
};

ORDINARY_BODY void split(const U* data, I* scratch, int n, int pos, U multiplier) {
    I terms[13], estimate = 0;
    ORDINARY_UNROLL
    for (int j=0; j<12; ++j) {
        const Field& f = moduli[j];
        const I raw = I(data[j*n+pos])*multiplier*f.inverse%f.q;
        terms[j] = raw > f.q/2 ? raw-f.q : raw;
        estimate += terms[j]*f.reciprocal;
    }
    // The true scaled coefficient has magnitude < Q/10000.
    terms[12] = -((estimate+(1LL<<39))>>40);
    Projection low, middle;
    I high = 0;
    ORDINARY_UNROLL
    for (int j=0; j<13; ++j) {
        low.add(terms[j],weights[j].low_fraction);
        middle.add(terms[j],weights[j].middle_fraction);
        high += terms[j]*weights[j].high;
    }
    const I first = low.rounded();
    const I second = middle.rounded();
    ORDINARY_UNROLL
    for (int k=0; k<limbs; ++k) {
        I a = -first*base[k];
        I b = (k==0 ? first : 0)-second*base[k];
        ORDINARY_UNROLL
        for (int j=0; j<13; ++j) {
            a += terms[j]*weights[j].low[k];
            b += terms[j]*weights[j].middle[k];
        }
        scratch[k*n+pos] = a;
        scratch[(k+limbs)*n+pos] = b;
    }
    scratch[2*limbs*n+pos] = high+second;
}

ORDINARY_BODY void join(const I* scratch, U* data, int n, int pos) {
    const int prev = (pos+n-1)%n;
    const int prev2 = (pos+n-2)%n;
    const I high = scratch[2*limbs*n+prev2];
    I carry = pos<2 ? -high : high;
    I digit[limbs];
    ORDINARY_UNROLL
    for (int k=0; k<limbs; ++k) {
        const I mid = scratch[(k+limbs)*n+prev];
        const I part = scratch[k*n+pos]+(pos==0 ? -mid : mid)+carry;
        digit[k] = k==limbs-1 ? part : (part & ((1LL<<27)-1));
        carry = part>>27;
    }
    ORDINARY_UNROLL
    for (int j=0; j<12; ++j) {
        const Field& f = moduli[j];
        I sum = 0;
        ORDINARY_UNROLL
        for (int k=0; k<limbs; ++k)
            sum += digit[k]*f.powers[k];
        const I x = sum%f.q;
        data[j*n+pos] = U(x<0 ? x+f.q : x);
    }
}
#undef ORDINARY_BODY
#undef ORDINARY_UNROLL

#if defined(__CUDACC__) || defined(__CUDA__)
constexpr int n = ordinary_constants::length;
static_assert(n%256==0);

__global__ void decompose(const U* data, I* scratch, U multiplier) {
    split(data,scratch,n,blockIdx.x*blockDim.x+threadIdx.x,multiplier);
}

__global__ void assemble(const I* scratch, U* data) {
    join(scratch,data,n,blockIdx.x*blockDim.x+threadIdx.x);
}
#endif
} // namespace ordinary_carry
