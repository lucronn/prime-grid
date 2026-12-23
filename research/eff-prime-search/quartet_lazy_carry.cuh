#pragma once

#include <cuda_runtime.h>
#include <stdint.h>
#include "quartet_radix.h"

// Field-major canonical input is the result of the folded transform, c/2048
// in each field. Output is an unscaled digit in all six fields, together
// with one parity byte per digit. The two parity buffers must be disjoint.
namespace quartet_lazy {
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;
constexpr U N = 1u << 22;
using quartet_radix::D;
constexpr U mask27 = (1u << 27)-1;
constexpr U mask26 = (1u << 26)-1;
constexpr U threads = 256;

// R=2^32, Q=product of the fields. Each scale is 2048*R/(Q/q) mod q.
// All q are 1 modulo 2^22, so q^-1 = 2-q modulo R.
template<U q, U scale>
__device__ __forceinline__ U weight(U x) {
    const U m = x*scale*(2u-q);
    const U d = __umulhi(x, scale) - __umulhi(m, q);
    return d < q ? d : d+q;
}

struct Weights {
    U r0, r1, r2, r3, r4, r5;

    __device__ __forceinline__ I sum(U a, U b, U c, U d, U e, U f) const {
        return I(W(r0)*a + W(r1)*b + W(r2)*c + W(r3)*d + W(r4)*e + W(r5)*f);
    }
};

// Divide r*2^bits+x by D using the top 32 bits and one correction.
// For 26 or 27 bits, the error is below 2^26/D + 2D/2^32 < 1.
template<U bits>
__device__ __forceinline__ U divide(U& r, U x) {
    constexpr U reciprocal = (W(1) << 58)/D;
    const U top = (r << (bits-26)) | (x >> 26);
    const U q = __umulhi(top, reciprocal);
    const U rem = (r << bits) + x - q*D;
    r = rem < D ? rem : rem-D;
    return q + U(rem >= D);
}

struct Digit {
    I low;
    S high;
};

struct Split {
    Digit first;
    Digit second;
    S third;
};

// B=D*2^53. A digit bound B/2+2^24+1 gives |c| < 0.984Q before
// multiplication by 3. Recover the CRT lift with known parity first.
template<U a>
__device__ __forceinline__ Split split(const U* src, const uint8_t* parity, U i) {
    const Weights t = {
        weight<998244353, 425507481>(src[i]),
        weight<985661441, 912466084>(src[N+i]),
        weight<943718401, 363381412>(src[2*N+i]),
        weight<935329793, 17284409>(src[3*N+i]),
        weight<918552577, 170378050>(src[4*N+i]),
        weight<897581057, 52945318>(src[5*N+i])
    };
    // c=sum(t_i*(Q/q_i))-h*Q. In characteristic two only diagonals
    // survive, and the minus sign at wrap disappears. Q and Q/q_i are odd.
    const U diagonal = (i & 1) ? 0 : parity[i/2] ^ parity[i/2+N/2];
    const U odd = (diagonal ^ t.r0 ^ t.r1 ^ t.r2 ^ t.r3 ^ t.r4 ^ t.r5) & 1;
    // Columns start at bits 0,27,53,80,106,133. Q>>165 = 15310.
    // Truncation drops fewer than 3 units from the numerator and one
    // from the denominator. The error in the quotient is below 0.001.
    // Choose the nearest integer of parity odd.
    const I top = t.sum(65875, 66716, 69681, 70306, 71590, 73263);
    const I h = 2*((U(top >> 32) + (odd ? 0u : 15310u))/30620u) + odd;
    // Split a*c with bias (B+B^2)/2 + 2^24*B^2 so division is unsigned.
    const I x0 = a*(t.sum(117440513,130023425,37748737,46137345,62914561,83886081)
                     - h*41943041);
    const I x1 = a*(t.sum(51904546,62783522,26607651,62783523,4063267,3670051)
                     - h*36175914) + 33554432 + (x0 >> 27);
    const I x2 = a*(t.sum(104154060,8627153,120382435,59909094,74032110,80561143)
                     - h*104482259) + D/2 + (x1 >> 26);
    const I x3 = a*(t.sum(22678909,16743091,5411689,65260431,9649115,48856892)
                     - h*17184192) + 33554432 + (x2 >> 27);
    const I x4 = a*(t.sum(53043268,48008909,71020530,63833043,82159014,38921000)
                     - h*88402163) + quartet_radix::bias106 + (x3 >> 26);
    const I x5 = a*(top - h*65759741263183LL) + quartet_radix::bias133 + (x4 >> 27);
    U r = U(x5 >> 26);
    const U q3 = divide<26>(r, U(x5) & mask26);
    const U q2 = divide<27>(r, U(x4) & mask27);
    const U q1 = divide<26>(r, U(x3) & mask26);
    const U q0 = divide<27>(r, U(x2) & mask27);
    U s = q3;
    const U last = divide<27>(s, q2);
    const I first = ((x1 & mask26) << 27) + (x0 & mask27);
    const I second = (I(q1) << 27) + q0;
    return {{first - (I(1)<<52), S(r)-S(D/2)},
            {second - (I(1)<<52), S(s)-S(D/2)},
            S(last)-(1<<24)};
}

// Evaluate a signed three-word digit modulo q in one Montgomery step.
// Offset the high word to keep the numerator nonnegative.
template<U q>
__device__ __forceinline__ U residue(U lo, U mid, S hi) {
    constexpr U r1 = (W(1)<<32) % q;
    constexpr U r2 = W(r1)*r1 % q;
    constexpr U r3 = W(r1)*r2 % q;
    constexpr U correction = q - (W(r3)<<16) % q;
    const W z = W(lo)*r1 + W(mid)*r2 + W(hi+65536)*r3 + correction;
    const U m = U(z)*(2u-q);
    U x = U(z >> 32) + q - __umulhi(m,q);
    if (x >= q) x -= q;
    if (x >= q) x -= q;
    return x;
}

template<U a>
__global__ void carry(const U* __restrict__ src, U* __restrict__ dst,
                      const uint8_t* __restrict__ parity, uint8_t* __restrict__ next) {
    __shared__ Digit second[threads];
    __shared__ S third[threads], correction[threads];
    const U lane = threadIdx.x;
    const U position = blockIdx.x*(threads-2)+lane-2;
    const U i = position & (N-1);
    const Split parts = split<a>(src, parity, i);
    second[lane] = parts.second;
    third[lane] = parts.third;
    __syncthreads();

    // a*c_i = u_i + B*v_i + B^2*w_i. Recenter u_i+v_(i-1)
    // before adding w_(i-2) and the previous digit's unit correction.
    // This limits the redundancy to 2^24+1 with no global carry chain.
    const Digit v = second[lane ? lane-1 : 0];
    I low = parts.first.low + (i ? v.low : -v.low);
    S high = parts.first.high + (i ? v.high : -v.high);
    const S rounded = high + S((low+(I(1)<<52)) >> 53);
    const S c = S(rounded > S(D/2)) - S(rounded < -S(D/2));
    correction[lane] = c;
    high -= c*S(D);
    __syncthreads();
    if (lane < 2 || position >= N) return;

    const S w = third[lane-2], prev = correction[lane-1];
    low += (i >= 2 ? w : -w) + (i ? prev : -prev);
    high += S(low >> 53);
    const U lo = U(low);
    const U mid = (U(low >> 32) & 0x1fffffu) | (U(high) << 21);
    const S hi = high >> 11;
    next[i] = lo & 1;
    dst[i] = residue<998244353>(lo, mid, hi);
    dst[N+i] = residue<985661441>(lo, mid, hi);
    dst[2*N+i] = residue<943718401>(lo, mid, hi);
    dst[3*N+i] = residue<935329793>(lo, mid, hi);
    dst[4*N+i] = residue<918552577>(lo, mid, hi);
    dst[5*N+i] = residue<897581057>(lo, mid, hi);
}
} // namespace quartet_lazy

inline void carry_lazy(const uint32_t* src, uint32_t* dst, const uint8_t* parity_in,
                       uint8_t* parity_out, unsigned multiplier) {
    constexpr unsigned threads = quartet_lazy::threads;
    constexpr unsigned blocks = (quartet_lazy::N + threads-3)/(threads-2);
    if (multiplier == 1)
        quartet_lazy::carry<1><<<blocks, threads>>>(src, dst, parity_in, parity_out);
    else
        quartet_lazy::carry<3><<<blocks, threads>>>(src, dst, parity_in, parity_out);
}
