#pragma once

#include <stdint.h>

// The only production inputs here are the two fixed base choices for
// (D*2^53)^(2^22)+1 and q = 1+k*2^23, 2^61 < q < 2^72.
#if defined(__CUDACC__) || defined(__CUDA__)
#define GFN_INLINE __host__ __device__ __forceinline__
#else
#define GFN_INLINE inline
#endif

namespace gfn_screen {
using U = uint32_t;
using W = uint64_t;
using Big = unsigned __int128;
constexpr U bits = 25;
constexpr U mask = (1u << bits)-1;
constexpr W lower = W(1) << 38;
constexpr W upper = W(1) << 49;
constexpr U high_d = 90999989;
constexpr U low_d = 77137957;

struct Digits {
    U a, b, c;

    GFN_INLINE explicit Digits(Big x) : a(U(x)&mask), b(U(x >> bits)&mask), c(U(x >> (2*bits))) {}

    GFN_INLINE Big value() const {
        return (Big(c) << (2*bits)) | (W(b) << bits) | a;
    }
};

struct Position {
    Big q;
    Digits modulus;
    double scale;
    Big minus;

    // q is exactly 1 modulo 2^23. Conversion to binary64 loses at
    // most one part in 2^53. The estimate is used only to choose
    // between three nearby integer quotients during initialization.
    GFN_INLINE explicit Position(W k) : q((Big(k) << 23)+1), modulus(q),
        scale(0x1p25 / (double(k)*0x1p23+1.0)), minus(q-shift(Big(1) << 50)) {}

    GFN_INLINE Big shift(Big x) const {
        const double approx = double(W(x >> 32))*0x1p32+U(x);
        const U quotient = U(approx*scale);
        Big z = (x << bits)-Big(quotient)*q;
        if (z >> 127) z += q;
        return z >= q ? z-q : z;
    }

    // Three iterations of standard radix-2^25 Montgomery multiplication.
    // The multiplier -q^-1 is q-2 modulo 2^25. Each inner column is
    // below 2^52. x < 2q gives a result below q + 4q^2/R < 1.5q.
    GFN_INLINE Digits square(Digits x) const {
        const U limbs[3] = {x.a, x.b, x.c};
        Digits result(0);
        #pragma unroll
        for (int i = 0; i < 3; ++i) {
            const W u = limbs[i];
            const W low = result.a+u*x.a;
            const W m = (U(low)*(modulus.a-2u)) & mask;
            const W middle = result.b+u*x.b+m*modulus.b+((low+m*modulus.a) >> bits);
            const W top = result.c+u*x.c+m*modulus.c+(middle >> bits);
            result.a = U(middle)&mask;
            result.b = U(top)&mask;
            result.c = U(top >> bits);
        }
        return result;
    }

    GFN_INLINE Big finish(Big encoded) const {
        Digits x(encoded);
        #pragma unroll
        for (int j = 0; j < 22; ++j) x = square(x);
        const Big result = x.value();
        return result >= q ? result-q : result;
    }

    GFN_INLINE Big candidate(U odd) const {
        // D*2^28 is below q, and 28 + 4*25 = 53 + 75.
        Big x = W(odd) << 28;
        #pragma unroll
        for (int j = 0; j < 4; ++j) x = shift(x);
        return finish(x);
    }

    GFN_INLINE Big positive_control(Big root) const {
        return finish(shift(shift(shift(root))));
    }
};
}  // namespace gfn_screen

#undef GFN_INLINE
