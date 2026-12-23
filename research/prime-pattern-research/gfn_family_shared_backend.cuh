// Ordinary input and output are unscaled and canonical on all twelve planes.
// Only the private transform workspace uses the unnormalized pair-fold scale.
#pragma once
#include "gfn_family_wide_transform.cuh"
#include "gfn_discovery_ordinary_carry.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define WIDE_FN __device__ __forceinline__
#define WIDE_TABLE static __device__ __constant__
#else
#define WIDE_FN inline
#define WIDE_TABLE inline constexpr
#endif

namespace shared_wide {
namespace ntt = dither_transform;
namespace op = dither_transform::detail;
namespace crt = ordinary_carry;
using ntt::U;
using ntt::W;
using crt::I;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using ntt::uint2;
#endif
static_assert(ntt::fields == 12 && ntt::size == 1<<21);
constexpr int lanes = 256;
constexpr int pitch = lanes+2;

struct FastField {
    uint2 inverse;
    U powers[crt::limbs];
};

#include "gfn_family_wide_fields.h"
#undef WIDE_TABLE

// At a conjugate pair the two coordinates represent a+bX and c+dX,
// with X^2 equal to a signed parent root. Both sums are below 8q^2.
WIDE_FN void product_fold(U* x, const U* y, U q, const uint2* w, int start) {
    #pragma unroll
    for (int pair = 0; pair < 8; ++pair) {
        const int i = 2*pair;
        const U a = op::reduce(x[i],2*q);
        const U b = op::reduce(x[i+1],2*q);
        const U c = op::reduce(y[i],2*q);
        const U d = op::reduce(y[i+1],2*q);
        const uint2 parent = w[start+(3+pair/2)*131072];
        const U weighted = op::times(pair&1 ? 2*q-d : d,parent,q);
        x[i] = op::finish<false>(W(a)*c+W(b)*weighted,q);
        x[i+1] = op::finish<false>(W(a)*d+W(b)*c,q);
    }
}

// Keep both low and middle remainders in limb form until the sign of
// the wrap is known. A tile includes the preceding two raw coefficients.
WIDE_FN void split(const U* data, int n, int pos, U factor, I* tile, int slot) {
    I terms[13], estimate = 0;
    #pragma unroll
    for (int j = 0; j < 12; ++j) {
        const auto& f = crt::moduli[j];
        const U x = data[j*n+pos]*factor;
        const I raw = op::reduce(op::times(x,fast[j].inverse,f.q),f.q);
        terms[j] = raw > f.q/2 ? raw-f.q : raw;
        estimate += terms[j]*f.reciprocal;
    }
    terms[12] = -((estimate+(1LL<<39))>>40);
    crt::Projection low, middle;
    I high = 0;
    #pragma unroll
    for (int j = 0; j < 13; ++j) {
        low.add(terms[j],crt::weights[j].low_fraction);
        middle.add(terms[j],crt::weights[j].middle_fraction);
        high += terms[j]*crt::weights[j].high;
    }
    const I first = low.rounded();
    const I second = middle.rounded();
    #pragma unroll
    for (int k = 0; k < crt::limbs; ++k) {
        I a = -first*crt::base[k];
        I b = (k == 0 ? first : 0)-second*crt::base[k];
        #pragma unroll
        for (int j = 0; j < 13; ++j) {
            a += terms[j]*crt::weights[j].low[k];
            b += terms[j]*crt::weights[j].middle[k];
        }
        tile[k*pitch+slot] = a;
        tile[(k+crt::limbs)*pitch+slot] = b;
    }
    tile[2*crt::limbs*pitch+slot] = high+second;
}

WIDE_FN void join(const I* tile, int lane, U* output, int n, int pos) {
    const I high = tile[2*crt::limbs*pitch+lane];
    I carry = pos < 2 ? -high : high;
    I digit[crt::limbs];
    #pragma unroll
    for (int k = 0; k < crt::limbs; ++k) {
        const I prev = tile[(k+crt::limbs)*pitch+lane+1];
        const I part = tile[k*pitch+lane+2]+(pos == 0 ? -prev : prev)+carry;
        digit[k] = k == crt::limbs-1 ? part : (part & ((1LL<<27)-1));
        carry = part>>27;
    }
    #pragma unroll
    for (int j = 0; j < 12; ++j) {
        const U q = crt::moduli[j].q;
        // The bias is zero modulo q and keeps a signed dot product
        // positive. Montgomery reduction removes the radix of fast.powers.
        I sum = I(q)<<30;
        #pragma unroll
        for (int k = 0; k < crt::limbs; ++k) sum += digit[k]*fast[j].powers[k];
        output[j*n+pos] = op::reduce(op::finish<false>(W(sum),q),q);
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
WIDE_FN void forward(U* x, U* scratch, const uint2* w, U q, int row, int lane) {
    op::run<false,false,4,512>(x,q,w,row);
    op::reorder<256,16>(x,scratch,lane);
    op::run<false,false,4,8192>(x,q,w,row*16+lane/16);
    op::reorder<16,1>(x,scratch,lane);
    op::run<false,false,3,131072>(x,q,w,row*256+lane);
}

__global__ void __launch_bounds__(256,2) product_middle(U* left, const U* right, const uint2* table) {
    __shared__ U scratch[4096];
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int physical = op::paired_row(blockIdx.x);
    const int row = op::row_start(physical);
    const int pos = field*ntt::size+physical*4096+lane;
    const uint2* w = table+field*ntt::length;
    const U q = w[0].x;
    U x[16], y[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) {
        x[i] = left[pos+i*lanes];
        y[i] = right[pos+i*lanes];
    }
    forward(x,scratch,w,q,row,lane);
    forward(y,scratch,w,q,row,lane);
    const int start = row*256+lane;
    product_fold(x,y,q,w,start);
    op::run<false,true,3,131072>(x,q,w,start);
    op::reorder<1,16>(x,scratch,lane);
    op::run<false,true,4,8192>(x,q,w,row*16+lane/16);
    op::reorder<16,256>(x,scratch,lane);
    op::run<false,true,4,512>(x,q,w,row);
    #pragma unroll
    for (int i = 0; i < 16; ++i) left[pos+i*lanes] = x[i];
}

__global__ void carry(const U* data, U* output, U multiplier) {
    __shared__ I tile[crt::stride*pitch];
    const int lane = threadIdx.x;
    const int pos = blockIdx.x*lanes+lane;
    split(data,ntt::size,pos,multiplier,tile,lane+2);
    if (lane < 2) split(data,ntt::size,(pos+ntt::size-2)%ntt::size,multiplier,tile,lane);
    __syncthreads();
    join(tile,lane,output,ntt::size,pos);
}

inline void checked(cudaError_t error) {
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}

// Caller owns the disjoint workspace and table. Both operands are read
// into scratch before the final carry writes the possibly aliased output.
inline void calculate(U* dst, const U* x, const U* y, U factor,
                      U* left, U* right, const uint2* table) {
    if (!dst || !x || !y || !left || !right || !table ||
        (factor != 1 && (factor != 3 || x != y)))
        throw std::invalid_argument("invalid wide operation");
    const dim3 outer(256,ntt::fields);
    const dim3 inner(512,ntt::fields);
    op::columns<false,false><<<outer,512>>>(left,x,table);
    checked(cudaGetLastError());
    if (x == y) {
        op::middle<false><<<inner,lanes>>>(left,table);
    } else {
        op::columns<false,false><<<outer,512>>>(right,y,table);
        checked(cudaGetLastError());
        product_middle<<<inner,lanes>>>(left,right,table);
    }
    checked(cudaGetLastError());
    op::columns<false,true><<<outer,512>>>(left,left,table);
    checked(cudaGetLastError());
    carry<<<ntt::size/lanes,lanes>>>(left,dst,factor);
    checked(cudaGetLastError());
}
#endif
} // namespace shared_wide
#undef WIDE_FN
