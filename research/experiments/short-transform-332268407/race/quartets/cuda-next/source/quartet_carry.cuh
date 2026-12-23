#pragma once

#include <cuda_runtime.h>
#include <stdint.h>
#include "quartet_radix.h"

// Negacyclic square in base B = D * 2^53. Field-major inputs
// and outputs are canonical and unscaled in two disjoint registers.
namespace quartet_carry {

using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;
constexpr U N = 1u << 22;
using quartet_radix::D;
constexpr U mask27 = (1u << 27)-1;
constexpr U mask26 = (1u << 26)-1;
constexpr U threads = 256;

// Q = product of the six primes. On input t_i = a * c * (Q/q_i)^-1
// modulo q_i. INV is that inverse times R=2^32 modulo q_i. Since
// q_i=1 modulo 2^23, q_i^-1 modulo R is 2-q_i.
template<U q, U inv, U a>
__device__ __forceinline__ U weight(U x) {
    constexpr U scale = W(inv)*a % q;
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

// Divide r*2^bits + x by D, given r<D and bits equal to 26 or 27.
// The high estimate drops at most 2^26/D + 2D/2^32 < 1 quotient
// unit. The provisional remainder is below 2D and fits one word.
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

// Center each of the first two base-B digits by adding (B+B^2)/2.
// An extra 2^24*B^2 keeps every division unsigned. If |d|<=B+2^24,
// then |a*c| <= 3*N*(B+2^24)^2 < 0.15*Q and the final quotient
// after removing its bias has magnitude below 2^24.
template<U a>
__device__ __forceinline__ Split split(const U* src, U index) {
    const Weights t = {
        weight<2130706433, 1369610189, a>(src[index]),
        weight<2113929217,   16595712, a>(src[N+index]),
        weight<2088763393, 1331210655, a>(src[2*N+index]),
        weight<2013265921,  991954977, a>(src[3*N+index]),
        weight<1811939329,  312018660, a>(src[4*N+index]),
        weight<1711276033,   80639121, a>(src[5*N+index])
    };
    // Columns of Q/q_i, Q, and the bias start at 0,27,53,80,106,133
    // bits. |column sum| < 6*2^58. The last column alone recovers
    // h=round(sum(t_i/q_i)). Truncating it at bit 165 drops fewer
    // than 4 units of the numerator, and Q>>165 equals 1,255,795.
    const I top = t.sum(2531367, 2551457, 2582197, 2679030, 2976700, 3151800);
    const I h = (U(top >> 32) + 627897u) / 1255795u;
    I x0 = t.sum(75497473, 92274689, 117440513, 58720257, 125829121, 92274689)
           - h*58720257;
    I x1 = t.sum(16777288, 30408776, 58720328, 66060361, 53477450, 5242955)
           - h*7340120 + 33554432 + (x0 >> 27);
    I x2 = t.sum(26218605, 20451451, 123736208, 103813329, 37753221, 39326179)
           - h*72358253 + D/2 + (x1 >> 26);
    I x3 = t.sum(61402519, 4517573, 61927566, 10941967, 51840463, 60100174)
           - h*24638045 + 33554432 + (x2 >> 27);
    I x4 = t.sum(10315368, 39156903, 99458696, 20973584, 23281932, 24637724)
           - h*80797161 + quartet_radix::bias106 + (x3 >> 26);
    const I x5 = top - h*5393600114940392LL + quartet_radix::bias133 + (x4 >> 27);

    // Divide (biased coefficient >> 53) by D. Divide its quotient
    // above bit 52 by D once more to obtain the third digit.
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

// Combine the three signed digit words in one Montgomery reduction.
// The high word has magnitude <2^16. Offset it by 2^16 and add the
// congruent correction to avoid a negative numerator. For all six q,
// numerator/R + q < 2^32 and numerator/R < 2*q.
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
__global__ void carry(const U* __restrict__ src, U* __restrict__ dst) {
    // Two halo threads per block make both incoming terms available
    // without a global carry buffer, a spin loop or another kernel.
    __shared__ Digit second[threads];
    __shared__ S third[threads];
    const U lane = threadIdx.x;
    const U index = blockIdx.x * (threads-2) + lane - 2;
    const Split parts = split<a>(src, index & (N-1));
    second[lane] = parts.second;
    third[lane] = parts.third;
    __syncthreads();
    if (lane < 2 || index >= N) return;

    // λc_i = u_i + B*v_i + B²*w_i. The coefficient at i is therefore
    // u_i + v_(i-1) + w_(i-2), with a sign change across B^N = -1.
    const Digit v = second[lane-1];
    const S w = third[lane-2];
    const I low = parts.first.low + (index ? v.low : -v.low) + (index >= 2 ? w : -w);
    const S high = parts.first.high + (index ? v.high : -v.high) + S(low >> 53);
    const U lo = U(low);
    const U mid = (U(low >> 32) & 0x1fffffu) | (U(high) << 21);
    const S hi = high >> 11;
    dst[index] = residue<2130706433>(lo, mid, hi);
    dst[N+index] = residue<2113929217>(lo, mid, hi);
    dst[2*N+index] = residue<2088763393>(lo, mid, hi);
    dst[3*N+index] = residue<2013265921>(lo, mid, hi);
    dst[4*N+index] = residue<1811939329>(lo, mid, hi);
    dst[5*N+index] = residue<1711276033>(lo, mid, hi);
}
} // namespace quartet_carry

inline void carry_square(const uint32_t* src, uint32_t* dst, unsigned multiplier) {
    constexpr unsigned threads = quartet_carry::threads;
    constexpr unsigned blocks = (quartet_carry::N + threads-3)/(threads-2);
    if (multiplier == 1)
        quartet_carry::carry<1><<<blocks, threads>>>(src, dst);
    else
        quartet_carry::carry<3><<<blocks, threads>>>(src, dst);
}
