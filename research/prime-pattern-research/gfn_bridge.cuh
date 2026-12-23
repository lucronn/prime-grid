#pragma once

// Include after the ordinary and lazy quartet engines. The status word is
// sticky: 1 invalid lazy sample, 2 invalid regular digit, 4 unequal values.
namespace gfn {
using U = uint32_t;

namespace bridge {
using I = int64_t;
constexpr U length = transform::size;
constexpr I radix_high = I(quartet_radix::D) << 21;  // B / 2^32
constexpr U threads = 256;

struct Digit {
    U low;
    I high;  // signed digit = low + high*2^32
};

template<U p>
__device__ __forceinline__ U encode(Digit digit) {
    return quartet_carry::residue<p>(digit.low, U(digit.high), int(digit.high >> 32));
}

template<bool Small, int Index>
constexpr U field = Small ? lazy::primes[Index] : transform::primes[Index];

template<bool Small>
__device__ __forceinline__ bool decode(const U* src, Digit& digit) {
    // Garner reconstruction in three fields. The complete signed interval is
    // much shorter than p*q*r, so a valid digit has a unique lift.
    constexpr I p = field<Small, 0>, q = field<Small, 1>, r = field<Small, 2>;
    constexpr I pq = p*q;
    constexpr I inverse_p = Small ? 657107549 : 2113929091;
    constexpr I inverse_pq = Small ? 36297251 : 417756812;
    static_assert(p*inverse_p % q == 1 && (pq % r)*inverse_pq % r == 1);
    constexpr I limit = Small ? radix_high/2 : radix_high;
    constexpr U extra = (1u << 24) + Small;
    static_assert((pq >> 32)*(r/2) > limit+1);
    const I a = src[0], b = src[length], c = src[2*length];
    if (a >= p || b >= q || c >= r) return false;
    const I pair = a + p*((b + q - a%q)*inverse_p % q);
    const I t = (c + r - pair%r)*inverse_pq % r;
    // Split pair + top*pq at bit 32. pair < 2^62, |top| < 2^30,
    // so the signed sum in the low limb fits even for corrupt inputs.
    const I top = t > r/2 ? t-r : t;
    const I low = pair + top*U(pq);
    digit = {U(low), top*(pq >> 32) + (low >> 32)};
    if (digit.high > limit || digit.high < -limit-1 ||
        (digit.high == limit && digit.low > extra) ||
        (digit.high == -limit-1 && digit.low < 0u-extra)) return false;
    return src[3*length] == encode<field<Small, 3>>(digit)
        && src[4*length] == encode<field<Small, 4>>(digit)
        && src[5*length] == encode<field<Small, 5>>(digit);
}

__device__ __forceinline__ bool convert(U* dst, const U* src, uint8_t parity) {
    Digit digit;
    if (!decode<true>(src, digit) || (digit.low & 1u) != parity) return false;
    dst[0]        = encode<field<false, 0>>(digit);
    dst[length]   = encode<field<false, 1>>(digit);
    dst[2*length] = encode<field<false, 2>>(digit);
    dst[3*length] = encode<field<false, 3>>(digit);
    dst[4*length] = encode<field<false, 4>>(digit);
    dst[5*length] = encode<field<false, 5>>(digit);
    return true;
}

// For equal values, delta_i+c_i = B*c_{i+1} and c_length = -c_0.
// |delta_i| < 3(B-1) forces |c_i| <= 2 throughout, so -delta_i
// modulo eight uniquely specifies each carry, even across the wrap.
__device__ __forceinline__ int incoming(Digit x, Digit y) {
    return int((y.low-x.low+4u) & 7u)-4;
}

__device__ __forceinline__ bool consistent(Digit x, Digit y, int current, int next) {
    const I low = I(x.low)-y.low+current;
    return current >= -2 && current <= 2 && U(low) == 0
        && x.high-y.high + low/(I(1) << 32) == radix_high*next;
}

#if defined(__CUDACC__) || defined(__CUDA__)
__global__ void widen_kernel(U* dst, const U* src, const uint8_t* parity, U* error) {
    const U i = blockIdx.x*threads+threadIdx.x;
    if (i < length && !convert(dst+i, src+i, parity[i])) atomicOr(error, 1u);
}

__global__ void compare_kernel(const U* lhs, const U* rhs, U* error) {
    // Last lane provides a one-digit halo for the output carry.
    __shared__ int carry[threads];
    const U lane = threadIdx.x;
    const U position = blockIdx.x*(threads-1)+lane;
    const U index = position % length;
    Digit x{}, y{};
    if (!decode<false>(lhs+index, x) || (rhs && !decode<false>(rhs+index, y)))
        atomicOr(error, 2u);
    const int c = incoming(x, y);
    carry[lane] = position == length ? -c : c;
    __syncthreads();
    if (position < length && lane+1 < threads && !consistent(x, y, c, carry[lane+1]))
        atomicOr(error, 4u);
}
#endif
} // namespace bridge

#if defined(__CUDACC__) || defined(__CUDA__)
inline void widen(U* output, const U* input, const uint8_t* parity, U* error) {
    constexpr U block = bridge::threads;
    bridge::widen_kernel<<<(bridge::length+block-1)/block,block>>>(output,input,parity,error);
    transform::check(cudaGetLastError());
}

// Two modular zeroes compare equal. A null rhs denotes literal zero.
inline void compare(const U* lhs, const U* rhs, U* error) {
    constexpr U block = bridge::threads;
    bridge::compare_kernel<<<(bridge::length+block-2)/(block-1),block>>>(lhs,rhs,error);
    transform::check(cudaGetLastError());
}
#endif
} // namespace gfn
