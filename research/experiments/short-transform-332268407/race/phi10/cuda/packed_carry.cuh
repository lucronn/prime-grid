#pragma once
#include <stdint.h>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif

// Six canonical field-major inputs contain 5*c/128. Output uses the
// same layout, unscaled. Source and destination must be disjoint.
namespace phi10_carry {
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;
constexpr U m = 1u << 20;
constexpr U threads = 128;
constexpr S D = 79200457;  // R = D * 2^53
constexpr I mask53 = (I(1) << 53)-1;
constexpr U mask27 = (1u << 27)-1, mask26 = (1u << 26)-1;

struct Digit {
    I lo;
    S hi;
};

struct Parts {
    Digit first, second;
    S third;
};

// Each scale is 2^32 * 128 / (5 * (Q/q)) mod q. The inverse of q
// modulo 2^32 is 2-q since all six primes are 1 modulo 2^20.
template<U q, U scale>
__device__ __forceinline__ U weight(U x) {
    const U t = x*scale*(2u-q);
    const U d = __umulhi(x, scale) - __umulhi(t, q);
    return d < q ? d : d+q;
}

struct Weights {
    U r0, r1, r2, r3, r4, r5;
    __device__ __forceinline__ I sum(U a, U b, U c, U d, U e, U f) const {
        return I(W(r0)*a + W(r1)*b + W(r2)*c + W(r3)*d + W(r4)*e + W(r5)*f);
    }
};

// Divide r*2^bits+x by D with one correction, as in quartet_lazy_carry.
// The underestimate is below 2^26/D + 2D/2^32 < 1 quotient unit.
template<U bits>
__device__ __forceinline__ U divide(U& r, U x) {
    constexpr U reciprocal = (W(1)<<58)/D;
    const U top = (r << (bits-26)) | (x >> 26);
    const U q = __umulhi(top, reciprocal);
    const U rem = (r << bits) + x - q*D;
    r = rem < D ? rem : rem-D;
    return q + U(rem >= D);
}

template<U multiplier, U stride>
__device__ __forceinline__ Parts split(const U* src) {
    static_assert(multiplier == 1 || multiplier == 11);
    const Weights t = {
        weight<907018241, 58076332>(src[0]),
        weight<938475521, 824874845>(src[stride]),
        weight<943718401, 500748536>(src[2*stride]),
        weight<975175681, 236905538>(src[3*stride]),
        weight<985661441, 618943714>(src[4*stride]),
        weight<1053818881, 58510199>(src[5*stride])
    };
    // c = sum(t_i * Q/q_i) - h Q, |c| < 0.473 Q by the joint lift.
    // Columns begin at bits 0,27,53,80,106,133. At bit 165, truncation
    // loses <3 units from the numerator and <1 from Q, quotient error
    // <0.001. Recover h before multiplying by the witness.
    const I top = t.sum(82385,79624,79181,76627,75812,70909);
    const I h = (U(top >> 32)+8699u)/17398u;
    // Bias by (R+R^2)/2+2^24*R^2 for unsigned division. Even with 11,
    // |column| < 4.88e18, and the unbiased third digit is below 2^24.
    const I x0 = multiplier*(t.sum(65011713,33554433,28311553,131072001,120586241,52428801)
                             - h*32505857);
    const I x1 = multiplier*(t.sum(27746340,39526436,20553764,49537059,17735715,52289571)
                             - h*35069995) + 33554432 + (x0 >> 27);
    const I x2 = multiplier*(t.sum(7167784,32848154,34419352,18857354,21020294,84306665)
                             - h*21466773) + 39600228 + (x1 >> 26);
    const I x3 = multiplier*(t.sum(46772992,7088839,54527056,35795691,45701349,50883743)
                             - h*28102671) + 33554432 + (x2 >> 27);
    const I x4 = multiplier*(t.sum(112230582,40235465,126507866,92120090,66866781,27151944)
                             - h*62822403) + 98356968 + (x3 >> 26);
    const I x5 = multiplier*(top - h*74725456218020LL) + 784089071993780LL + (x4 >> 27);
    U r = U(x5 >> 26);
    const U q3 = divide<26>(r, U(x5) & mask26);
    const U q2 = divide<27>(r, U(x4) & mask27);
    const U q1 = divide<26>(r, U(x3) & mask26);
    const U q0 = divide<27>(r, U(x2) & mask27);
    U s = q3;
    const U last = divide<27>(s, q2);
    const I first = ((x1 & mask26) << 27) + (x0 & mask27);
    const I second = (I(q1) << 27) + q0;
    return {{first-(I(1)<<52), S(r)-D/2}, {second-(I(1)<<52), S(s)-D/2},
            S(last)-(1<<24)};
}

__device__ __forceinline__ bool less(Digit a, Digit b) {
    return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
}

__device__ __forceinline__ void descending(Digit& a, Digit& b) {
    const bool swap = less(a,b);
    const Digit first = swap ? b : a;
    b = swap ? a : b;
    a = first;
}

// Minimize 5*sum(x_i^2)-sum(x_i)^2, including the fixed fifth zero.
// For the cut lowering the k largest residues by R, the change divided
// by 2R is k(5-k)R/2 + k*sum(x_i) - 5*sum(top k). Low tag bits restore
// original coordinates and break equal costs in packed.py's input order.
__device__ __forceinline__ void joint(Digit* z, S* carry) {
    Digit key[4];
    I totalLo = 0;
    S totalHi = 0;
    #pragma unroll
    for (U j=0; j<4; ++j) {
        const S sign = (j&1) ? -1 : 1;
        const I lo = sign*z[j].lo;
        const S hi = sign*z[j].hi + S(lo >> 53);
        const S k = S(hi >= D) - S(hi < 0) - S(hi < -D);
        const S upper = hi-k*D;
        const I lower = lo & mask53;
        carry[j] = sign*k;
        key[j] = {8*lower+j, upper};
        totalLo += lower;
        totalHi += upper;
    }
    descending(key[0],key[1]);
    descending(key[2],key[3]);
    descending(key[0],key[2]);
    descending(key[1],key[3]);
    descending(key[1],key[2]);
    const bool hasZero = key[3].hi == 0 && key[3].lo < 4;
    Digit best{hasZero ? key[3].lo : 4, 0};
    I prefixLo = 0;
    S prefixHi = 0;
    U mask = 0, chosen = 0;
    #pragma unroll
    for (S k=1; k<=4; ++k) {
        const Digit item = key[k-1];
        const U tag = U(item.lo)&3;
        mask |= 1u << tag;
        prefixLo += item.lo >> 3;
        prefixHi += item.hi;
        const I lo = k*totalLo - 5*prefixLo;
        const S hi = k*(5-k)/2*D + k*totalHi - 5*prefixHi + S(lo >> 53);
        const Digit cost{8*(lo & mask53)+tag, hi};
        if (less(cost,best)) {
            best = cost;
            chosen = mask;
        }
    }
    #pragma unroll
    for (U j=0; j<4; ++j) {
        carry[j] += (j&1 ? -1 : 1)*S((chosen >> j)&1);
        z[j].hi -= carry[j]*D;
    }
}

template<U q>
__device__ __forceinline__ U residue(U lo, U mid, S hi) {
    constexpr U r1 = (W(1)<<32) % q;
    constexpr U r2 = W(r1)*r1 % q;
    constexpr U r3 = W(r1)*r2 % q;
    constexpr U correction = q - (W(r3)<<16) % q;
    const W z = W(lo)*r1 + W(mid)*r2 + W(hi+65536)*r3 + correction;
    const U t = U(z)*(2u-q);
    U x = U(z >> 32) + q - __umulhi(t,q);
    if (x >= q) x -= q;
    if (x >= q) x -= q;
    return x;
}

// One thread owns a four-coordinate row. Three left halo rows supply
// v_(r-1), h_(r-2) and the previous row's joint-lift correction.
struct Shared {
    I lo[4][threads];
    S hi[4][threads], third[4][threads], adjustment[4][threads];
};

template<U multiplier, U height>
__device__ __forceinline__ void load(const U* src, U r, U lane, Shared& s, Digit* z) {
    #pragma unroll
    for (U j=0; j<4; ++j) {
        const Parts p = split<multiplier,4*height>(src+j*height+r);
        z[j] = p.first;
        s.lo[j][lane] = p.second.lo;
        s.hi[j][lane] = p.second.hi;
        s.third[j][lane] = p.third;
    }
}

__device__ __forceinline__ void center(U r, U lane, Shared& s, Digit* z) {
    // At a row wrap, shifting a column maps (a,b,c,d) to
    // (-d,a+d,b-d,c+d), since W^4 = -1+W-W^2+W^3.
    #pragma unroll
    for (U j=0; j<4; ++j) {
        const S sign = j&1 ? 1 : -1;
        const U prev = j ? j-1 : 0;
        const U a = lane-1, b = lane-2;
        if (r == 0) {
            z[j].lo += (j ? s.lo[prev][a] : 0) + sign*s.lo[3][a];
            z[j].hi += (j ? s.hi[prev][a] : 0) + sign*s.hi[3][a];
        } else {
            z[j].lo += s.lo[j][a];
            z[j].hi += s.hi[j][a];
        }
        z[j].lo += r < 2 ? (j ? s.third[prev][b] : 0) + sign*s.third[3][b]
                         : s.third[j][b];
    }
    S k[4];
    joint(z,k);
    #pragma unroll
    for (U j=0; j<4; ++j) s.adjustment[j][lane] = k[j];
}

template<U height>
__device__ __forceinline__ void store(U* dst, U r, U lane, const Shared& s, const Digit* z) {
    #pragma unroll
    for (U j=0; j<4; ++j) {
        const U prev = j ? j-1 : 0;
        const S k = r ? s.adjustment[j][lane-1] :
            (j ? s.adjustment[prev][lane-1] : 0) + (j&1 ? 1 : -1)*s.adjustment[3][lane-1];
        const I low = z[j].lo + k;
        const S high = z[j].hi + S(low >> 53);
        const U lo = U(low);
        const U mid = (U(low >> 32) & 0x1fffffu) | (U(high) << 21);
        const S hi = high >> 11;
        constexpr U n = 4*height;
        U* out = dst+j*height+r;
        out[0] = residue<907018241>(lo,mid,hi);
        out[n] = residue<938475521>(lo,mid,hi);
        out[2*n] = residue<943718401>(lo,mid,hi);
        out[3*n] = residue<975175681>(lo,mid,hi);
        out[4*n] = residue<985661441>(lo,mid,hi);
        out[5*n] = residue<1053818881>(lo,mid,hi);
    }
}

#ifdef __CUDACC__
template<U multiplier>
__global__ void carry(const U* __restrict__ src, U* __restrict__ dst) {
    __shared__ Shared s;
    Digit z[4];
    const U lane = threadIdx.x;
    const U position = blockIdx.x*(threads-3)+lane-3;
    const U r = position & (m-1);
    load<multiplier,m>(src,r,lane,s,z);
    __syncthreads();
    if (lane >= 2) center(r,lane,s,z);
    __syncthreads();
    if (lane >= 3 && position < m) store<m>(dst,r,lane,s,z);
}
#endif
} // namespace phi10_carry

#ifdef __CUDACC__
inline void packed_carry(const uint32_t* src, uint32_t* dst, unsigned multiplier) {
    constexpr unsigned threads = phi10_carry::threads;
    constexpr unsigned blocks = (phi10_carry::m + threads-4)/(threads-3);
    if (multiplier == 1)
        phi10_carry::carry<1><<<blocks,threads>>>(src,dst);
    else
        phi10_carry::carry<11><<<blocks,threads>>>(src,dst);
}
#endif
