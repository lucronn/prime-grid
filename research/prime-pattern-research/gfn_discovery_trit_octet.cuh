#pragma once
#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define TRIT_OCTET_INLINE __host__ __device__ __forceinline__
#else
#define TRIT_OCTET_INLINE inline
#endif

namespace trit_octet {
using S = int32_t;
using U = uint32_t;
using I = int64_t;

// Both forms avoid overflowing x + K/2 for a full-range signed input.
template<int Shift>
TRIT_OCTET_INLINE S fold(S x, S q) {
    if constexpr (Shift == 28) {
        const S j = S((I(x) * 16 + (I(1) << 31)) >> 32);
        return S(U(x) - U(j) * U(q));
    }
    const S j = ((x >> (Shift - 1)) + 1) >> 1;
    return S(U(x) - U(j) * U(q));
}

template<int Shift>
TRIT_OCTET_INLINE S output_fold(S x, S q) {
    const S j = (x + (S(1) << (Shift - 1))) >> Shift;
    return S(U(x) - U(j) * U(q));
}

TRIT_OCTET_INLINE S finish(I z, S q) {
    const S k = S(U(z) * (2u - U(q)));
    // Low words agree exactly, so the high-word subtraction cannot borrow.
    return S(z >> 32) - S((I(k) * q) >> 32);
}

TRIT_OCTET_INLINE S biased(I v, S q, U bias) {
    const S k = S(U(v) * (2u - U(q)) - bias);
    // The low word of v - q*k is bias. Keep the borrow in the wide operation.
    return S((v - I(q) * k) >> 32);
}

template<int Shift>
TRIT_OCTET_INLINE void mix(I p, I t, S q, S& a, S& b) {
    if constexpr (Shift == 30) {
        const I g = p + t;
        const U bias = (0u - (U(g) & 1u)) & U(q >> 1);
        a = biased((g >> 1) + t, q, bias);
        b = biased((g >> 1) + p, q, bias);
    } else {
        const S u = finish(p, q);
        const S v = finish(t, q);
        const S g = u + v;
        a = g + 2 * v;
        b = g + 2 * u;
    }
}

// Keep the rotated destination and all four source offsets compile-time
// constants. A dynamic index here sends the rotation path to local memory.
template<int Index, int Kind, int Shift>
TRIT_OCTET_INLINE void dot(S* x, S q, S correction, S& suffix,
                           const S* u, const S* v, const S* a, const S* b) {
    constexpr int last = 3 + Index / 2;
    const S* left = (Index & 1) ? v : u;
    const S* right = (Index & 1) ? b : a;
    I acc = I(suffix) * (I(1) << 32);
    #pragma unroll
    for (int j = 0; j < 4; ++j) acc += I(left[last - j]) * right[j];
    const S word = finish(acc, q);
    if constexpr (Kind == 2) {
        x[Index] = suffix;
        suffix = Index ? fold<Shift>(word, q) : word;
    } else if constexpr (Kind == 1) {
        if constexpr (Index > 0) x[Index - 1] = -output_fold<Shift>(word, q);
        else x[7] = finish(I(word) * correction, q);
    } else if constexpr (Shift == 28) {
        x[Index] = word;
    } else {
        x[Index] = output_fold<Shift>(word, q);
    }
    if constexpr (Index > 0)
        dot<Index - 1, Kind, Shift>(x, q, correction, suffix, u, v, a, b);
}

// A row contains the wrapped coefficients 1..3 followed by coefficients 0..3.
template<int Kind, int Shift>
TRIT_OCTET_INLINE void child(S* x, S q, S twist, S correction) {
    S u[7], v[7], a[4], b[4];
    #pragma unroll
    for (int i = 0; i < 4; ++i) {
        u[3 + i] = fold<Shift>(x[2 * i], q);
        v[3 + i] = fold<Shift>(x[2 * i + 1], q);
    }
    #pragma unroll
    for (int i = 0; i < 3; ++i) {
        u[i] = finish(I(u[4 + i]) * twist, q);
        v[i] = finish(I(v[4 + i]) * twist, q);
    }

    // P = U^2 and T = Y V^2, Y = X^2. Double a narrow input on cross terms.
    mix<Shift>(I(u[3]) * u[3] + I(2 * u[2]) * u[4] + I(u[1]) * u[5],
               I(2 * v[2]) * v[3] + I(2 * v[1]) * v[4], q, a[0], b[0]);
    mix<Shift>(I(2 * u[3]) * u[4] + I(2 * u[2]) * u[5],
               I(v[3]) * v[3] + I(2 * v[2]) * v[4] + I(v[1]) * v[5], q, a[1], b[1]);
    mix<Shift>(I(2 * u[3]) * u[5] + I(u[4]) * u[4] + I(u[2]) * u[6],
               I(2 * v[3]) * v[4] + I(2 * v[2]) * v[5], q, a[2], b[2]);
    mix<Shift>(I(2 * u[3]) * u[6] + I(2 * u[4]) * u[5],
               I(2 * v[3]) * v[5] + I(v[4]) * v[4] + I(v[2]) * v[6], q, a[3], b[3]);

    S suffix = 0;
    dot<7, Kind, Shift>(x, q, correction, suffix, u, v, a, b);
    if constexpr (Kind == 2) {
        const S c = finish(I(suffix) * correction, q);
        #pragma unroll
        for (int i = 0; i < 7; ++i) {
            x[i] = output_fold<Shift>(c - x[i], q);
        }
        x[7] = c;
    }
}

// Kind 0 plain T, 1 rotation S, 2 prefix S. Prefix inputs already contain B^i.
// Constants are centered Montgomery weights. Output divide by R^2, and by two
// on Shift 30. Prefix inverse roots also remove B^(i+1). Every |output| <= q.
template<int Kind, int Shift>
TRIT_OCTET_INLINE void terminal(S* x, S q, S twist, S pos, S neg) {
    static_assert((Kind == 0 && (Shift == 28 || Shift == 29)) ||
                  (Kind == 1 && Shift == 30) ||
                  (Kind == 2 && (Shift == 29 || Shift == 30)));
    child<Kind, Shift>(x, q, twist, pos);
    child<Kind, Shift>(x + 8, q, -twist, neg);
}
}  // namespace trit_octet

#undef TRIT_OCTET_INLINE
