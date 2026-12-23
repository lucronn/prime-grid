// The two tables store a power of the N-th root of 2 and its reciprocal.
// Use the low 24 bits of the product. The scale factor 2/N lives in hi.
INLINE ulong2 phase_weights(__global const ulong2 *pairs, uint digit) {
    const uint phase = (0u - 332268407u) * digit;
    const ulong2 lo = pairs[digit & 4095u];
    const ulong2 hi = pairs[4096u + ((phase >> 12) & 4095u)];
    return mod_mul2(lo, hi);
}

INLINE void phase_four(ulong2 *out, uint group, __global const ulong2 *pairs) {
    #pragma unroll
    for (uint i = 0; i < 4; ++i) out[i] = phase_weights(pairs, 4 * group + i);
}

// Some Marin kernels address a single weight in the old transposed layout.
#undef W2_AT
#undef LOAD_W2_4
#define W2_AT(I) phase_weights(weight2, 4u * ((I) % (N_SZ / 4)) + ((I) / (N_SZ / 4)))
#define LOAD_W2_4(DST, BASE) phase_four(DST, BASE, weight2)
