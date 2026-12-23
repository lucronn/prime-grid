// The binary transform has W bins before this stage and B lines after it.
// Input rows are [r][t][d][u], output rows are [slot][v][d].
#if RADIX == 5

inline void split_five(thread uint2* x) {
    const uint2 total = addp(x[0], addp(addp(x[1], x[2]), addp(x[3], x[4])));
    const uint2 a = subp(x[0], x[2]);
    const uint2 c = subp(x[1], x[4]);
    const uint2 da = subp(x[4], x[3]);
    const uint2 dc = subp(x[2], x[3]);
    const uint2 ba = betap(da);
    const uint2 bc = betap(dc);
    // b_minus = -1 - b_plus.
    x[0] = total;
    x[1] = addp(a, ba);
    x[2] = addp(c, bc);
    x[3] = subp(subp(a, da), ba);
    x[4] = subp(subp(c, dc), bc);
}

inline void join_five(thread uint2* x) {
    const uint2 inv_diff = uint2(0u, 2126293891u); // 1 / (b_plus - b_minus)
    const uint2 da = mulp(subp(x[1], x[3]), inv_diff);
    const uint2 dc = mulp(subp(x[2], x[4]), inv_diff);
    const uint2 a = subp(x[1], betap(da));
    const uint2 c = subp(x[2], betap(dc));
    const uint2 delta = addp(da, dc);
    const uint2 numerator = subp(subp(x[0], addp(a, c)), addp(delta, delta));
    x[3] = scalep(numerator, 858993459u); // divide by 5
    x[2] = addp(x[3], dc);
    x[4] = addp(x[3], da);
    x[0] = addp(x[2], a);
    x[1] = addp(x[4], c);
}

#else

// For the root w used by scalar_tail, entries at index m are
// (w^m + w^-m)/2 and (w^m - w^-m)/2 in the base field.
#if RADIX == 9
constant uint symmetric_roots[RADIX] = {
    1u, 1693082228u, 586798891u, 1073741823u, 2015086175u,
    2015086175u, 1073741823u, 586798891u, 1693082228u
};
constant uint antisymmetric_roots[RADIX] = {
    0u, 1219784641u, 277691671u, 439735912u, 1205390677u,
    942092970u, 1707747735u, 1869791976u, 927699006u
};
constant uint middle_inverse = 1908874353u; // 1 / 9
#elif RADIX == 11
constant uint symmetric_roots[RADIX] = {
    1u, 558939091u, 951289690u, 136443684u, 286538687u, 1288014318u,
    1288014318u, 286538687u, 136443684u, 951289690u, 558939091u
};
constant uint antisymmetric_roots[RADIX] = {
    0u, 1886736629u, 1129561163u, 143966213u, 67084308u, 960443073u,
    1187040574u, 2080399339u, 2003517434u, 1017922484u, 260747018u
};
constant uint middle_inverse = 1952257861u; // 1 / 11
#else
#error Unsupported odd radix
#endif

// Opposite slots share scalar products. The inverse swaps the opposite
// frequencies and folds its normalization into the common binary phase.
inline void mix_odd(thread uint2* x, bool inverse) {
    uint2 sums[RADIX / 2], diffs[RADIX / 2];
    const uint2 first = x[0];
    #pragma unroll
    for (uint j = 1; j <= RADIX / 2; ++j) {
        sums[j - 1] = addp(x[j], x[RADIX - j]);
        diffs[j - 1] = subp(x[j], x[RADIX - j]);
        x[0] = addp(x[0], sums[j - 1]);
    }
    #pragma unroll
    for (uint k = 1; k <= RADIX / 2; ++k) {
        uint2 even = first;
        uint2 odd = uint2(0u);
        #pragma unroll
        for (uint j = 1; j <= RADIX / 2; ++j) {
            const uint m = (k * j) % RADIX;
            even = addp(even, scalep(sums[j - 1], symmetric_roots[m]));
            odd = addp(odd, scalep(diffs[j - 1], antisymmetric_roots[m]));
        }
        x[inverse ? RADIX - k : k] = addp(even, odd);
        x[inverse ? k : RADIX - k] = subp(even, odd);
    }
}

#endif

kernel void middle_in(const device uint2* input [[buffer(0)]],
                      device uint2* output [[buffer(1)]],
                      const device uint2* roots [[buffer(2)]],
                      uint gid [[thread_position_in_grid]]) {
    const uint u = gid % W;
    const uint d = gid / W;
    const uint line = u * H + d;
    const uint2 phase = roots[(d * u) % L];
#if RADIX == 5
    // For v = u + l W, root^(t H v) = root^(t H u) (-1)^(l t).
    const uint2 second_phase = roots[(d * (u + W)) % L];
    const uint2 twist = roots[H * u];
    uint2 low[5], high[5];
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        const uint2 a = input[r * L + gid];
        const uint2 b = mulp(input[r * L + gid + H * W], twist);
        low[r] = mulp(addp(a, b), phase);
        high[r] = mulp(subp(a, b), second_phase);
    }
    split_five(low);
    split_five(high);
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        output[r * L + line] = low[r];
        output[r * L + line + H * W] = high[r];
    }
#else
    uint2 x[RADIX];
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) x[r] = mulp(input[r * L + gid], phase);
    mix_odd(x, false);
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) output[r * L + line] = x[r];
#endif
}

kernel void middle_out(const device uint2* input [[buffer(0)]],
                       device uint2* output [[buffer(1)]],
                       const device uint2* roots [[buffer(2)]],
                       uint gid [[thread_position_in_grid]]) {
    const uint u = gid % W;
    const uint d = gid / W;
    const uint line = u * H + d;
    const uint2 phase = conjp(roots[(d * u) % L]);
#if RADIX == 5
    const uint2 first_inv = scalep(phase, 1073741824u); // divide by 2
    const uint2 second_inv = scalep(conjp(roots[(d * (u + W)) % L]), 1073741824u);
    const uint2 twist_inv = conjp(roots[H * u]);
    uint2 low[5], high[5];
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        low[r] = input[r * L + line];
        high[r] = input[r * L + line + H * W];
    }
    join_five(low);
    join_five(high);
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        const uint2 a = mulp(low[r], first_inv);
        const uint2 b = mulp(high[r], second_inv);
        output[r * L + gid] = addp(a, b);
        output[r * L + gid + H * W] = mulp(subp(a, b), twist_inv);
    }
#else
    const uint2 phase_inv = scalep(phase, middle_inverse);
    uint2 x[RADIX];
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) x[r] = input[r * L + line];
    mix_odd(x, true);
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) output[r * L + gid] = mulp(x[r], phase_inv);
#endif
}
