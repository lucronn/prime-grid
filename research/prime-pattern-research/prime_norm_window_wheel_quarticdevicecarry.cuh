#pragma once

#include <cstddef>
#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define QGPU_DIGIT_INLINE __host__ __device__ __forceinline__
#else
#define QGPU_DIGIT_INLINE inline
#endif

namespace qgpu {
namespace carry_detail {

using U = unsigned long long;
using S = long long;
constexpr unsigned n = 3u << 19;
constexpr unsigned count = 4*n;
constexpr unsigned groups = count/32;
#if defined(QUARTIC_INNER) && !defined(QUARTIC_CONFIRM)
constexpr int quartic_a = 83052291, quartic_t = 1, quartic_v = -72;
#elif defined(QUARTIC_PANEL)
constexpr int quartic_a = QUARTIC_A, quartic_t = QUARTIC_T, quartic_v = QUARTIC_V;
#elif defined(QUARTIC_STRESS)
constexpr int quartic_a = 83050879, quartic_t = -1, quartic_v = 239;
#elif defined(QUARTIC_OUTER) && !defined(QUARTIC_CONFIRM)
constexpr int quartic_a = 83048220, quartic_t = 1, quartic_v = -7;
#else
constexpr int quartic_a = 83048220, quartic_t = -1, quartic_v = 1;
#endif
static_assert((-1LL >> 1) == -1);
static_assert(quartic_a/n == 52 && quartic_a%n);
static_assert(quartic_t == -1 || quartic_t == 1);
static_assert(-239 <= quartic_v && quartic_v <= 239);

// Recoding changes a limb toward the opposite sign only when its magnitude
// is at least one. The incoming unit therefore leaves |d| <= B = 2^53.
// The body row has norm at most 479, so it fits before the factor 2*top.
// For |v|>7 move its quotient into the next digit first (at most 958).
// The other rows have norm at most 15. X^6 has coefficients at most
// 57359 in magnitude (v^2-v-1 at v=-239). Including scale and bias
// gives |carry| <= 1024.
constexpr S max_base = 1LL << 53;
constexpr bool split_top = quartic_v > 7 || quartic_v < -7;
constexpr S max_correction = 4*15*max_base + 4*57359;
constexpr int max_extra = 6*4*958;
constexpr int max_high = 6*(1 << (128-2*52));
static_assert(479*max_base < (1LL << 62));
static_assert(6*(max_correction+2*max_base)+max_extra+max_high+max_base/2 < (1LL << 62));

// Fractional part of a/n. The numerator modulo twice the denominator
// encodes both the radix schedule and the parity of ceil(j*a/n).
constexpr unsigned divisor = quartic_a%3 == 0 ? 3 : 1;
constexpr unsigned denominator = n/divisor;
constexpr unsigned increment = (quartic_a%n)/divisor;
QGPU_DIGIT_INLINE unsigned phase(unsigned j) {
    constexpr unsigned binary = 2*n/3;
    static_assert((binary & (binary-1)) == 0);
    // If 3 divides a, reduction by 3 leaves a power-of-two denominator.
    // Modulo 2*denominator the 32-bit product may wrap harmlessly.
    if constexpr (divisor == 3)
        return (increment*j + denominator-1) & (binary-1);
    // Remove the power of two before the constant 32-bit remainder.
    U numerator = U(increment)*j + denominator-1;
    return (unsigned(numerator) & (binary-1)) + (unsigned(numerator/binary)%3)*binary;
}

QGPU_DIGIT_INLINE unsigned width(unsigned j) {
    unsigned remainder = phase(j);
    if (remainder >= denominator) remainder -= denominator;
    return 52 + (remainder >= denominator-increment);
}

QGPU_DIGIT_INLINE int choice(S x, unsigned threshold, unsigned bits) {
    S magnitude = x < 0 ? -x : x;
    unsigned rounded = unsigned((magnitude*64 + (1LL << (bits-1))) >> bits);
    return threshold < rounded ? (x < 0 ? -1 : 1) : 0;
}

QGPU_DIGIT_INLINE int recode_one(const S* input, const unsigned char* table, S* data,
                                 unsigned j) {
    unsigned bits = width(j);
    int current = choice(input[j], table[j], bits);
    int previous = j ? choice(input[j-1], table[j-1], width(j-1)) : 0;
    data[j] = input[j] - current*(1LL << bits) + previous;
    return current;
}

struct Fields {
    U p, q, multiplier, cancellation, pq_lo, pq_hi;
};

// Only the host needs 128-bit arithmetic. The smaller modulus comes first.
inline Fields fields(U p, U q) {
    U x = q, y = p;
    __int128 last = 0, current = 1;
    while (y) {
        __int128 next = last - (x/y)*current;
        U remainder = x%y;
        last = current;
        current = next;
        x = y;
        y = remainder;
    }
    if (x != 1) return {};
    U inverse = U(last < 0 ? last+q : last);
    U multiplier = U((__uint128_t(inverse) << 64) % q);
    U reciprocal = 1;
    for (int k = 1; k < 64; k *= 2) reciprocal *= 2-q*reciprocal;
    return {p, q, multiplier, multiplier*reciprocal, p*q, U((__uint128_t(p)*q) >> 64)};
}

QGPU_DIGIT_INLINE U mul_hi(U a, U b) {
#if defined(__CUDA_ARCH__)
    return __umul64hi(a, b);
#else
    return U((__uint128_t(a)*b) >> 64);
#endif
}

struct Correction {
    S low;
    int carry;
};

QGPU_DIGIT_INLINE Correction correct(S body, int top, S bias, unsigned bits) {
    if constexpr (split_top) {
        S digit = body & ((1LL << bits)-1);
        return {2*top*digit+bias, 2*top*int(body >> bits)};
    }
    return {2*top*body+bias, 0};
}

struct Site {
    unsigned parity;
    Correction correction[4];
};

QGPU_DIGIT_INLINE Site prepare(const S* data, unsigned i, int top) {
    Site s{};
    // A diagonal at i+k*n survives iff i and ceil(i*a/n)+k*a are
    // both even. With odd a the two sets of four diagonals alternate.
    if ((i & 1) == 0) {
        const S* d = data + i/2;
        bool odd = phase(i) >= denominator;
        if (!odd) {
            unsigned b0 = d[0] & 1, b2 = d[n] & 1, b4 = d[2*n] & 1, b6 = d[3*n] & 1;
            if constexpr (quartic_v & 1) {
                unsigned common = b0^b6;
                s.parity = (b2^common) | (b0 << 1) | ((b4^common) << 2) | (b6 << 3);
            } else {
                s.parity = (b2^b6) | (b0 << 1) | ((b4^b0) << 2) | (b6 << 3);
            }
        }
        if (odd == (quartic_a & 1)) {
            unsigned b1 = d[n/2] & 1, b3 = d[3*n/2] & 1;
            unsigned b5 = d[5*n/2] & 1, b7 = d[7*n/2] & 1;
            if constexpr (quartic_v & 1)
                s.parity ^= b7 | ((b3^b7^b1) << 1) | ((b1^b7) << 2) | ((b5^b1) << 3);
            else
                s.parity ^= b7 | ((b3^b7) << 1) | (b1 << 2) | ((b5^b1^b7) << 3);
        }
    }
    if (top) {
        // Reduce 2*top*X^2*body + top^2*X^6 by X^4+tX^3+vX^2+1.
        constexpr int t = quartic_t, v = quartic_v;
        S d0 = data[i], d1 = data[i+n], d2 = data[i+2*n], d3 = data[i+3*n];
        S square = i == 0 ? top*top : 0;
        S common = t*d3-d2;
        unsigned bits = width(i);
        s.correction[0] = correct(common, top, (v-1)*square, bits);
        s.correction[1] = correct(-d3, top, t*square, bits);
        s.correction[2] = correct(d0+v*common, top, (v*v-v-1)*square, bits);
        s.correction[3] = correct(d1-t*d2+(1-v)*d3, top, t*(2*v-1)*square, bits);
    }
    return s;
}

struct Pieces {
    S low, middle;
    int high;
};

// CRT gives u in [0,pq). The parity bit chooses u or u-pq, assuming
// |coefficient| < pq. Split before scaling to preserve the 129th bit.
QGPU_DIGIT_INLINE Pieces split(Fields f, U rp, U rq, unsigned parity, Correction correction,
                               int scale, unsigned w, unsigned next) {
    U delta = rq-rp + (rq < rp ? f.q : 0);
    U a = mul_hi(delta, f.multiplier);
    U b = mul_hi(delta*f.cancellation, f.q);
    U factor = a-b + (a < b ? f.q : 0);
    U lo = f.p*factor + rp;
    U hi = mul_hi(f.p, factor) + (lo < rp);
    bool negative = (lo^parity) & 1;
    if (negative) {
        hi -= f.pq_hi + (lo < f.pq_lo);
        lo -= f.pq_lo;
    }
    S low = S(lo & ((1ULL << w)-1));
    S middle = S(((lo >> w) | (hi << (64-w))) & ((1ULL << next)-1));
    int high = int(hi >> (w+next-64)) - (negative ? 1 << (128-w-next) : 0);
    return {scale*(low+correction.low), scale*(middle+correction.carry), scale*high};
}

// A coefficient occupies three consecutive radices. Each warp leaves
// its last two pieces for the next warp and sends local carries one lane.
struct alignas(16) Boundary {
    S low;
    int high, repair;
};
struct Scratch {
    Boundary edges[groups];
    int spill[groups];
    int exceptional;
};

QGPU_DIGIT_INLINE int balance(S value, unsigned w, S& digit) {
    S half = 1LL << (w-1);
    S biased = value+half;
    digit = (biased & (2*half-1))-half;
    return int(biased >> w);
}

// In the fused path only the first three lanes are still raw. The other
// lanes were recoded after local balancing, before the preceding warp's
// boundary arrived. Boundary.repair carries the last choice on this path.
QGPU_DIGIT_INLINE bool emit_head(S* digits, const unsigned char* table,
                                 const Boundary* edges, unsigned g) {
    unsigned j = 32*g;
    unsigned w0 = width(j), w1 = width(j+1), w2 = width(j+2);
    S a = digits[j], b = digits[j+1], c = digits[j+2];
    int original = choice(c, table[j+2], w2);
    Boundary in = g ? edges[g-1] : Boundary{};
    int carry = balance(a+in.low, w0, a);
    carry = balance(b+in.high+carry, w1, b);
    if (balance(c+carry, w2, c)) return false;

    // With no group spill, the tail and its three landing sites are known
    // independently. Test each propagation before discarding its suffix.
    if (j == 0 || j == 2*n || j == 3*n) {
        S low = edges[groups-1].low, high = edges[groups-1].high;
        if constexpr (split_top) {
            high += low >> 53;
            low &= max_base-1;
        }
        int coefficient = j == 0 ? 1 : (j == 2*n ? quartic_v : quartic_t);
        carry = balance(a-coefficient*low, w0, a);
        carry = balance(b-coefficient*high+carry, w1, b);
        if (balance(c+carry, w2, c)) return false;
    }
    int last = choice(c, table[j+2], w2);
    if (last != original) return false;
    int first = choice(a, table[j], w0);
    int second = choice(b, table[j+1], w1);
    digits[j] = a-first*(1LL << w0)+in.repair;
    digits[j+1] = b-second*(1LL << w1)+first;
    digits[j+2] = c-last*(1LL << w2)+second;
    return true;
}

// If a local carry crossed the centered interval, normalize the entire
// group. Otherwise the untouched suffix is balanced once carry vanishes.
QGPU_DIGIT_INLINE int propagate(S* digits, unsigned begin, unsigned end,
                               S low, S high, bool repair = false) {
    int carry = balance(digits[begin]+low, width(begin), digits[begin]);
    carry = balance(digits[begin+1]+high+carry, width(begin+1), digits[begin+1]);
    for (unsigned j = begin+2; j < end && (carry || repair); ++j)
        carry = balance(digits[j]+carry, width(j), digits[j]);
    return carry;
}

QGPU_DIGIT_INLINE int join_one(S* digits, Scratch* work, unsigned g) {
    Boundary in = g ? work->edges[g-1] : Boundary{};
    int spill = propagate(digits, 32*g, 32*g+32, in.low, in.high, work->edges[g].repair);
    work->spill[g] = spill;
    return spill;
}

QGPU_DIGIT_INLINE int fold(S* digits, const Scratch* work) {
    int incoming = 0;
    if (work->exceptional) {
        // A carry traversed a full 32-digit group. Accumulate any number
        // of these exactly, including a chain through the final group.
        for (unsigned g = 1; g < groups; ++g) {
            incoming += work->spill[g-1];
            if (incoming) incoming = propagate(digits, 32*g, 32*g+32, incoming, 0);
        }
    }
    Boundary tail = work->edges[groups-1];
    S low = tail.low + work->spill[groups-1] + incoming;
    S high = tail.high;
    // Each join emits at most one unit after the second digit. Include
    // both final spills. Normalize before multiplying by a large v so
    // the first biased sum fits, and the second leaves at most a trit.
    constexpr S max_tail = 6*max_base + max_extra + max_high + 1024 + 2;
    static_assert(max_tail < 7*max_base);
    static_assert(239*max_base + max_base + 1 < (1LL << 62));
    static_assert(239LL*(max_high+7)+1024 < (1LL << 35));
    if constexpr (split_top) {
        high += low >> 53;
        low &= max_base-1;
    }
    // H = low + 2^width(0)*high. Replace H*X^4 by -H-vH*X^2-tH*X^3.
    int z = propagate(digits, 0, 2*n, -low, -high);
    z = propagate(digits, 2*n, 3*n, z-quartic_v*low, -quartic_v*high);
    return propagate(digits, 3*n, count, z-quartic_t*low, -quartic_t*high);
}

#if defined(__CUDACC__) || defined(__CUDA__)
static __global__ void recode_kernel(const S* input, const unsigned char* table,
                                     S* data, int* state) {
    unsigned j = blockIdx.x*blockDim.x + threadIdx.x;
    int last = recode_one(input, table, data, j);
    if (j == count-1) state[1] = state[0]+last;
}

template<bool emit>
static __device__ __forceinline__ void lift_site(unsigned i, const S* data, const U* rp,
        const U* rq, Fields f, int scale, S* digits, int* state, Scratch* work,
        const unsigned char* table) {
    if (i == 0) work->exceptional = 0;
    int top = state[1];
    if (top < -2 || top > 2) {
        if (i == 0) atomicExch(state+2, 1);
        top = 0;
    }
    Site site = prepare(data, i, top);
    unsigned w = width(i), next = width(i+1);
    unsigned lane = i & 31;
    constexpr unsigned mask = 0xffffffffu;
    #pragma unroll
    for (unsigned block = 0; block < 4; ++block) {
        unsigned j = i+block*n;
        U x = rp[j], y = rq[j];
        if (x >= f.p || y >= f.q) atomicExch(state+2, 1);
        Pieces parts = split(f, x, y, site.parity >> block, site.correction[block], scale, w, next);
        S middle = __shfl_up_sync(mask, parts.middle, 1);
        int high1 = __shfl_up_sync(mask, parts.high, 1);
        int high2 = __shfl_up_sync(mask, parts.high, 2);
        S local = parts.low + (lane ? middle : 0) + (lane >= 2 ? high2 : 0);
        S digit;
        int carry = balance(local, w, digit);
        int previous = __shfl_up_sync(mask, carry, 1);
        if (lane) digit += previous;
        S half = 1LL << (w-1);
        int repair = __any_sync(mask, digit < -half || digit >= half);
        if constexpr (emit) {
            if (repair && lane == 31) atomicExch(state+3, 1);
            int current = choice(digit, table[j], w);
            int prior = __shfl_up_sync(mask, current, 1);
            if (lane >= 3) digit += prior-current*(1LL << w);
            repair = current;
        }
        digits[j] = digit;
        if (lane == 31) work->edges[j/32] = {parts.middle+high1+carry, parts.high, repair};
    }
}

static __global__ void lift_kernel(const S* data, const U* rp, const U* rq, Fields f,
                                   int scale, S* digits, int* state, Scratch* work) {
    unsigned i = blockIdx.x*blockDim.x + threadIdx.x;
    lift_site<false>(i,data,rp,rq,f,scale,digits,state,work,nullptr);
}

static __global__ void join_kernel(S* digits, Scratch* work) {
    unsigned g = blockIdx.x*blockDim.x + threadIdx.x;
    if (join_one(digits, work, g) && g+1 < groups) atomicExch(&work->exceptional, 1);
}

static __global__ void fold_kernel(S* digits, int* state, const Scratch* work) {
    int trit = fold(digits, work);
    if (trit < -1 || trit > 1) state[2] = 1;
    state[0] = trit;
}

#ifdef QUARTIC_EMIT
static __global__ void emit_kernel(const S* data, const U* rp, const U* rq, Fields f,
        int scale, S* output, int* state, Scratch* work, const unsigned char* table) {
    unsigned i = blockIdx.x*blockDim.x + threadIdx.x;
    lift_site<true>(i,data,rp,rq,f,scale,output,state,work,table);
}

static __global__ void head_kernel(S* output, const unsigned char* table,
                                   const Scratch* work, int* state) {
    unsigned g = blockIdx.x*blockDim.x + threadIdx.x;
    if (!emit_head(output,table,work->edges,g)) atomicExch(state+3, 1);
}

// One block checks the sticky flag after both grids have finished. On a
// miss the old input, top and residues are still intact. Reuse the exact
// lift, join, fold and recoding code, with block barriers between phases.
static __global__ void finish_emit(const S* data, const U* rp, const U* rq, Fields f,
        int scale, S* output, int* state, Scratch* work, const unsigned char* table, S* raw) {
    unsigned id = threadIdx.x;
    if (!state[3]) {
        if (!id) {
            state[0] = 0;
            state[1] = work->edges[groups-1].repair;
        }
        return;
    }
    for (unsigned i = id; i < n; i += blockDim.x)
        lift_site<false>(i,data,rp,rq,f,scale,raw,state,work,nullptr);
    __syncthreads();
    for (unsigned g = id; g < groups; g += blockDim.x)
        if (join_one(raw,work,g) && g+1 < groups) atomicExch(&work->exceptional, 1);
    __syncthreads();
    if (!id) {
        int trit = fold(raw,work);
        if (trit < -1 || trit > 1) state[2] = 1;
        state[0] = trit;
        state[3] = 0;
        ++state[4];
    }
    __syncthreads();
    for (unsigned j = id; j < count; j += blockDim.x) {
        int last = recode_one(raw,table,output,j);
        if (j == count-1) state[1] = state[0]+last;
    }
}
#endif
#endif
} // namespace carry_detail

constexpr std::size_t carry_bytes = sizeof(carry_detail::Scratch);

#if defined(__CUDACC__) || defined(__CUDA__)
// All arrays are in natural order. The source and destination of each
// launch must be distinct. Scratch is a cudaMalloc-aligned region.
inline void recode_digits(const long long* input, const unsigned char* table,
                          long long* data, int* state) {
    carry_detail::recode_kernel<<<carry_detail::count/256, 256>>>(input, table, data, state);
}

inline void carry_digits(const long long* data, const unsigned long long* residues0,
                         const unsigned long long* residues1, unsigned long long prime0,
                         unsigned long long prime1, int scale, long long* output,
                         int* state, void* scratch
#ifdef QUARTIC_EMIT
                         , const unsigned char* table = nullptr, long long* raw = nullptr
#endif
                         ) {
    bool sorted = prime0 < prime1;
    auto f = sorted ? carry_detail::fields(prime0, prime1) : carry_detail::fields(prime1, prime0);
    if (f.p < 3 || !(f.p & f.q & 1) || (scale != 1 && scale != 3 && scale != 6)) {
        cudaMemsetAsync(state+2, 1, sizeof(int));
        return;
    }
    auto* work = static_cast<carry_detail::Scratch*>(scratch);
#ifdef QUARTIC_EMIT
    if (table && raw) {
        auto* rp = sorted ? residues0 : residues1;
        auto* rq = sorted ? residues1 : residues0;
        carry_detail::emit_kernel<<<carry_detail::n/256, 256>>>(
            data,rp,rq,f,scale,output,state,work,table);
        carry_detail::head_kernel<<<carry_detail::groups/256, 256>>>(output,table,work,state);
        carry_detail::finish_emit<<<1, 256>>>(data,rp,rq,f,scale,output,state,work,table,raw);
        return;
    }
#endif
    carry_detail::lift_kernel<<<carry_detail::n/256, 256>>>(
        data, sorted ? residues0 : residues1, sorted ? residues1 : residues0,
        f, scale, output, state, work);
    carry_detail::join_kernel<<<carry_detail::groups/256, 256>>>(output, work);
    carry_detail::fold_kernel<<<1, 1>>>(output, state, work);
}
#endif
} // namespace qgpu
#undef QGPU_DIGIT_INLINE
