#pragma once
#include "gfn_dither_refresh.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define EXPORT_INLINE __device__ __forceinline__
#else
#define EXPORT_INLINE inline
#endif

namespace dither_export {
using U = uint32_t;
using I = int64_t;
using Z = __int128;
constexpr Z C = Z(PACKED_D)*PACKED_D*(1<<16);
constexpr Z half = C/2;
constexpr U wide[] = {2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033};
constexpr U narrow[] = {2130706433, 2113929217, 1012924417, 1004535809, 998244353, 985661441,
                        975175681, 962592769, 950009857, 943718401, 935329793};
constexpr U threads = 256;
constexpr U halo = 8;
constexpr U stride = threads-halo;
static_assert(3256033567u <= PACKED_D && PACKED_D <= 3536515888u);

// Split six CRT cofactors and their product around C. The seventh weight
// subtracts the exact CRT quotient. No device-side 128-bit division.
struct Split {
    Z low = 0, high = 0;
    I estimate = 0;
};
#include "gfn_export_plan.h"

struct Pair {
    Z low, high;
    int outgoing;
};

template<U N>
EXPORT_INLINE Pair unpack(const U* src) {
    int weights[7];
    I sum = 0;
    #pragma unroll
    for (int j=0; j<6; ++j) {
        const U q = dither_refresh::primes[j+2];
        const U word = src[(j+2)*N];
        // An invalid word is rejected in the independent comparison below.
        weights[j] = dither_refresh::centered_weight(word < q ? word : 0, q,
                                                    dither_refresh::factors[j]);
        sum += weights[j];
    }
    weights[6] = -int((sum+(I(1)<<29)) >> 30);
    const Split parts = combine(weights);
    I e = (parts.estimate+(I(1)<<30)) >> 31;
    Z u = parts.low-C*e;
    const int adjust = int(u >= half)-int(u < -half);
    u -= C*adjust;
    const Z v = parts.high+e+adjust;
    const int h = int(v >= half)-int(v < -half);
    // Even invalid inputs must fit the three-word encoder.
    if (v < -C-half || v >= C+half) return {0,0,2};
    return {u, v-C*h, h};
}

struct Words {
    I low, middle, high;
    EXPORT_INLINE explicit Words(Z x) {
        low = U(x);
        middle = U(x>>32);
        high = I(x>>64);
    }

    template<I q>
    EXPORT_INLINE U residue() const {
        constexpr I r = (I(1)<<32)%q;
        constexpr I r2 = (r*r)%q;
        constexpr I a = r > q/2 ? r-q : r;
        constexpr I b = r2 > q/2 ? r2-q : r2;
        const I value = (low + middle*a + high*b)%q;
        return U(value < 0 ? value+q : value);
    }
};

template<U N, int j=0>
EXPORT_INLINE void store(U* dst, const Words& low, const Words& high) {
    dst[2*N*j] = low.residue<wide[j]>();
    dst[2*N*j+1] = high.residue<wide[j]>();
    if constexpr (j<5) store<N,j+1>(dst,low,high);
}

template<U N>
EXPORT_INLINE void convert_lane(const U* src, U* dst, int8_t* witness, U block, U lane,
                                int* shared) {
    const U pos = block*stride+lane-halo;
    const U i = pos & (N-1);
    const Pair x = unpack<N>(src+i);
    shared[lane] = x.outgoing;
#if defined(__CUDACC__) || defined(__CUDA__)
    __syncthreads();
#endif
    if (lane < halo || pos >= N) return;
    const int previous = i ? shared[lane-1] : -shared[lane-1];
    witness[i] = int8_t(x.outgoing);
    store<N>(dst+2*i, Words(x.low+previous), Words(x.high));
}

// Verify the staged wide output from scratch, using Garner reconstruction
// on the first three large fields and explicit reduction in the other three.
template<U N>
EXPORT_INLINE bool read_wide(const U* src, Z& digit) {
    constexpr I p = wide[0], q = wide[1], r = wide[2];
    constexpr I inv_p = 2113929091, inv_pq = 417756812;
    constexpr Z product = Z(p*q)*r;
    static_assert(p*inv_p%q == 1 && ((p*q)%r)*inv_pq%r == 1 && product > C+2);
    const I a = src[0], b = src[2*N], c = src[4*N];
    if (a>=p || b>=q || c>=r) return false;
    const I pair = a+p*((b+q-a%q)*inv_p%q);
    digit = pair+Z(p*q)*((c+r-pair%r)*inv_pq%r);
    if (digit>product/2) digit -= product;
    if (digit < -half-1 || digit > half) return false;
    const Words x(digit);
    return src[6*N] == x.residue<wide[3]>()
        && src[8*N] == x.residue<wide[4]>()
        && src[10*N] == x.residue<wide[5]>();
}

EXPORT_INLINE bool in_range(Z u, Z v) {
    // |u+C*v| <= C^2 + floor(C^2/2^19) + 46000. Compare limbs exactly.
    constexpr Z upper = C+(C>>19);
    constexpr Z lower = ((C%(1<<19))*C >> 19)+46000;
    static_assert(lower < C);
    if (v < 0) {
        u = -u;
        v = -v;
    }
    if (u < 0) {
        u += C;
        --v;
    }
    return v < upper || (v == upper && u <= lower);
}

template<U N, int j=0>
EXPORT_INLINE bool check_image(const U* src, const Words& u, const Words& v) {
    constexpr I q = narrow[j];
    constexpr I radix = C%q;
    constexpr I r = (I(1)<<32)%q;
    constexpr I unscale = r*r%q;
    const I word = src[j*N];
    if (word>=q || word*unscale%q != (u.residue<q>()+radix*v.residue<q>())%q) return false;
    if constexpr (j<10) return check_image<N,j+1>(src,u,v);
    return true;
}

template<U N>
EXPORT_INLINE bool verify(const U* src, const uint8_t* parity, const U* dst,
                          const int8_t* witness, U i) {
    const int h = witness[i];
    const int previous = i ? witness[i-1] : -int(witness[N-1]);
    if (h < -1 || h > 1 || previous < -1 || previous > 1) return false;
    Z low, high;
    if (!read_wide<N>(dst+2*i,low) || !read_wide<N>(dst+2*i+1,high)) return false;
    const Z u = low-previous, v = high+C*h;
    if (u < -half || u >= half || high >= half || high < -half) return false;
    return parity[i] == (U(u)&1) && in_range(u,v) && check_image<N>(src+i,Words(u),Words(v));
}

#if defined(__CUDACC__) || defined(__CUDA__)
constexpr U size = dither_refresh::size;

__global__ void convert(const U* src, U* dst, int8_t* witness) {
    __shared__ int shared[threads];
    convert_lane<size>(src,dst,witness,blockIdx.x,threadIdx.x,shared);
}

__global__ void validate(const U* src, const uint8_t* parity, const U* dst,
                         const int8_t* witness, U* error) {
    const U i = blockIdx.x*threads+threadIdx.x;
    if (i < size && !verify<size>(src,parity,dst,witness,i)) atomicOr(error,1u);
}
#endif
} // namespace dither_export
#undef EXPORT_INLINE
