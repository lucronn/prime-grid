// Checkpoints keep Y=(S/C)X in twelve canonical residue planes.
// Only the ordinary verifier and terminal proof remove the scale.
#pragma once
#include "gfn_discovery_boundary.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define ROTATED_FN __device__ __forceinline__
#define ROTATED_LOOP _Pragma("unroll")
#else
#define ROTATED_FN inline
#define ROTATED_LOOP
#endif

namespace rotated_checkpoint {
using boundary::I;
using boundary::Plan;
using boundary::U;
using boundary::center;
using boundary::dot;
using boundary::mod;
using boundary::word;

// Trusted tables use multiplier 1 and store all six weights shifted
// by 16 for redraw. The ordinary d=C/S boundary uses different weights.
ROTATED_FN void publish(const Plan& p, const U* image, U* wide, int n, int i) {
    const auto row = boundary::lift(p,image,n,i);
    ROTATED_LOOP
    for (int j=0; j<12; ++j)
        wide[j*n+i] = U(mod(dot(row.terms,p.publish[j]),p.ordinary[j]));
}

ROTATED_FN void restore(const Plan& p, const U* wide, U* image, uint8_t* bits, int n, int i) {
    const auto x = boundary::decode(p,p.forward,wide,0,n,i);
    bits[i] = uint8_t(x.low);
    ROTATED_LOOP
    for (int j=0; j<11; ++j) {
        const int q = p.fields[j];
        const int digit = mod(dot(x.terms,p.forward.project[j]),q);
        image[j*n+i] = U(center(I(digit)*p.scales[j],q));
    }
}

// Each check lifts from the opposite six wide planes. Comparing every
// residue to the same bounded digit also checks a cold import independently.
ROTATED_FN bool valid(const Plan& p, const U* image, const uint8_t* bits,
                      const U* wide, int n, int i) {
    ROTATED_LOOP
    for (int j=0; j<12; ++j)
        if (wide[j*n+i]>=U(p.ordinary[j])) return false;
    const auto x = boundary::decode(p,p.reverse,wide,6,n,i);
    if (bits[i]!=x.low) return false;
    I lower = 0, upper = -1;
    ROTATED_LOOP
    for (int j=0; j<6; ++j) {
        if (U(mod(dot(x.terms,p.reverse.mirror[j]),p.ordinary[j]))!=wide[j*n+i])
            return false;
        const I column = dot(x.terms,p.reverse.columns[j]);
        lower = (lower+column+p.radix[j])>>30;
        upper = (upper+column-p.radix[j])>>30;
    }
    // Sign extensions of e+C and e-C-1 implement the inclusive bound.
    if (lower<0 || upper>=0) return false;
    ROTATED_LOOP
    for (int j=0; j<11; ++j) {
        const int q = p.fields[j];
        const I raw = word(image[j*n+i]);
        if (raw<=-q || raw>=q) return false;
        const int digit = mod(dot(x.terms,p.reverse.project[j]),q);
        if ((I(digit)*p.scales[j]-raw)%q) return false;
    }
    return true;
}

// For a verified input, h=floor(e/C+draw/65536) belongs to {-1,0,1}.
// Exact signed base-2^30 columns resolve both ties without a reciprocal.
ROTATED_FN int level(const Plan& p, const U* image, const uint16_t* draws, int n, int i) {
    const auto row = boundary::lift(p,image,n,i);
    I lower = 0, upper = 0;
    ROTATED_LOOP
    for (int j=0; j<6; ++j) {
        const I column = dot(row.terms,p.shifted[j])+I(draws[i])*p.radix[j];
        lower = (lower+column)>>30;
        upper = (upper+column-65536LL*p.radix[j])>>30;
    }
    return 1-int(lower<0)-int(upper<0);
}

// Freeze and verify the entire source before drawing. Write to disjoint
// scratch and expose it only after every coordinate has passed.
ROTATED_FN bool redraw(const Plan& p, const U* image, const uint8_t* bits, const uint16_t* draws,
                       U* fresh, uint8_t* next, int n, int i) {
    if ((draws[i]&7)!=4 || bits[i]>1) return false;
    const int h = rotated_checkpoint::level(p,image,draws,n,i);
    const int prior = rotated_checkpoint::level(p,image,draws,n,i ? i-1 : n-1);
    const int incoming = i ? prior : -prior;
    next[i] = uint8_t(bits[i]^(incoming&1));
    ROTATED_LOOP
    for (int j=0; j<11; ++j) {
        const I delta = incoming-I(h)*p.base_mod[j];
        fresh[j*n+i] = U(center(word(image[j*n+i])+delta*p.scales[j],p.fields[j]));
    }
    return true;
}

#if defined(__CUDACC__) || defined(__CUDA__)
constexpr int length = 1<<21;
constexpr int threads = 256;
constexpr int blocks = length/threads;
// Each trial compiles one radix. Pin the plan in the same image as the
// transform so a stale upload cannot pair it with a different set of roots.
static __device__ __constant__ Plan active = boundary::scaled;

static __global__ void stage(const U* image, U* wide) {
    publish(active,image,wide,length,blockIdx.x*blockDim.x+threadIdx.x);
}
static __global__ void recover(const U* wide, U* image, uint8_t* bits) {
    restore(active,wide,image,bits,length,blockIdx.x*blockDim.x+threadIdx.x);
}
static __global__ void verify(const U* image, const uint8_t* bits, const U* wide, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (!valid(active,image,bits,wide,length,i)) atomicOr(alarm,1u);
}
static __global__ void refresh(const U* image, const uint8_t* bits, const uint16_t* draws,
                               U* fresh, uint8_t* next, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (!rotated_checkpoint::redraw(active,image,bits,draws,fresh,next,length,i)) atomicOr(alarm,1u);
}
#endif
} // namespace rotated_checkpoint
#undef ROTATED_FN
#undef ROTATED_LOOP
