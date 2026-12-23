// w = g^((p-1)/RADIX) mod p, p = 2^61 - 1, with g = 5 at radix
// nine and g = 3 otherwise. The tail uses w^k
// for the one-row advance of odd times odd. Opposite frequencies in
// the middle share products with (w^k + w^-k)/2 and (w^k - w^-k)/2.
#if RADIX == 5
constant ulong odd_roots[RADIX] = {
    1ul, 1781303817082419751ul, 725554454131936870ul,
    1910184110508252890ul, 194643636704778390ul
};
constant ulong symmetric_roots[RADIX] = {
    1ul, 2140895231500446046ul, 1317869282320094880ul,
    1317869282320094880ul, 2140895231500446046ul
};
constant ulong antisymmetric_roots[RADIX] = {
    0ul, 1946251594795667656ul, 1713528181025535941ul,
    592314828188158010ul, 359591414418026295ul
};
constant ulong middle_inverse = 2075258708292324556ul; // 1 / (2 * 5)
#elif RADIX == 9
constant ulong odd_roots[RADIX] = {
    1ul, 1102844585000305877ul, 594418010121383343ul,
    1669582390241348315ul, 569931187132395942ul, 1764280891523348030ul,
    636260618972345635ul, 633067237080992132ul, 2252987116782656529ul
};
constant ulong symmetric_roots[RADIX] = {
    1ul, 1677915850891481203ul, 1766664128208034713ul,
    1152921504606846975ul, 1167106039327871986ul, 1167106039327871986ul,
    1152921504606846975ul, 1766664128208034713ul, 1677915850891481203ul
};
constant ulong antisymmetric_roots[RADIX] = {
    0ul, 1730771743322518625ul, 1133596891127042581ul,
    516660885634501340ul, 1708668157018217907ul, 597174852195476044ul,
    1789182123579192611ul, 1172246118086651370ul, 575071265891175326ul
};
constant ulong middle_inverse = 2049638230412172401ul; // 1 / 9
#elif RADIX == 11
constant ulong odd_roots[RADIX] = {
    1ul, 54008984094220448ul, 145163580560702442ul, 485879364249547495ul,
    142745710241799902ul, 1798031321018017002ul, 1277361870895917617ul,
    103702435012065296ul, 25693150190086359ul, 618244203389745147ul,
    2266698407988980144ul
};
constant ulong symmetric_roots[RADIX] = {
    1ul, 1160353696041600296ul, 1534625396582070770ul, 255786257219816927ul,
    123224072626932599ul, 384775091350120334ul, 384775091350120334ul,
    123224072626932599ul, 255786257219816927ul, 1534625396582070770ul,
    1160353696041600296ul
};
constant ulong antisymmetric_roots[RADIX] = {
    0ul, 1199498297266314103ul, 916381193192325623ul, 230093107029730568ul,
    19521637614867303ul, 1413256229667896668ul, 892586779545797283ul,
    2286321371598826648ul, 2075749902183963383ul, 1389461816021368328ul,
    1106344711947379848ul
};
constant ulong middle_inverse = 2096220917466994501ul; // 1 / 11
#else
#error Unsupported odd radix
#endif

// Each odd radix divides p - 1. The inverse swaps the output frequencies
// and receives its normalization from the common binary phase.
inline void mix_odd(thread ulong2* x, bool inverse) {
    ulong2 sums[RADIX / 2], diffs[RADIX / 2];
    const ulong2 first = x[0];
    #pragma unroll
    for (uint j = 1; j <= RADIX / 2; ++j) {
        sums[j - 1] = addp(x[j], x[RADIX - j]);
        diffs[j - 1] = subp(x[j], x[RADIX - j]);
        x[0] = addp(x[0], sums[j - 1]);
    }
    #pragma unroll
    for (uint k = 1; k <= RADIX / 2; ++k) {
        ulong2 even = first;
        ulong2 odd = ulong2(0ul);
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

// Input rows are [r][t][d][u], output rows are [slot][v][d]. At radix
// five the extra binary butterfly produces v = u and v = u + W.
kernel void middle_in(const device ulong2* input [[buffer(0)]],
                      device ulong2* output [[buffer(1)]],
                      const device ulong2* roots [[buffer(2)]],
                      uint gid [[thread_position_in_grid]]) {
    const uint u = gid % W;
    const uint d = gid / W;
    const uint line = u * H + d;
    const ulong2 phase = roots[(d * u) % L];
#if RADIX == 5
    const ulong2 second_phase = roots[(d * (u + W)) % L];
    const ulong2 twist = roots[H * u];
    ulong2 low[5], high[5];
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        const ulong2 a = input[r * L + gid];
        const ulong2 b = mulp(input[r * L + gid + H * W], twist);
        low[r] = mulp(addp(a, b), phase);
        high[r] = mulp(subp(a, b), second_phase);
    }
    mix_odd(low, false);
    mix_odd(high, false);
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        output[r * L + line] = low[r];
        output[r * L + line + H * W] = high[r];
    }
#else
    ulong2 x[RADIX];
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) x[r] = mulp(input[r * L + gid], phase);
    mix_odd(x, false);
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) output[r * L + line] = x[r];
#endif
}

kernel void middle_out(const device ulong2* input [[buffer(0)]],
                       device ulong2* output [[buffer(1)]],
                       const device ulong2* roots [[buffer(2)]],
                       uint gid [[thread_position_in_grid]]) {
    const uint u = gid % W;
    const uint d = gid / W;
    const uint line = u * H + d;
    const ulong2 phase_inv = scalep(conjp(roots[(d * u) % L]), middle_inverse);
#if RADIX == 5
    const ulong2 second_inv = scalep(conjp(roots[(d * (u + W)) % L]), middle_inverse);
    const ulong2 twist_inv = conjp(roots[H * u]);
    ulong2 low[5], high[5];
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        low[r] = input[r * L + line];
        high[r] = input[r * L + line + H * W];
    }
    mix_odd(low, true);
    mix_odd(high, true);
    #pragma unroll
    for (uint r = 0; r < 5; ++r) {
        const ulong2 a = mulp(low[r], phase_inv);
        const ulong2 b = mulp(high[r], second_inv);
        output[r * L + gid] = addp(a, b);
        output[r * L + gid + H * W] = mulp(subp(a, b), twist_inv);
    }
#else
    ulong2 x[RADIX];
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) x[r] = input[r * L + line];
    mix_odd(x, true);
    #pragma unroll
    for (uint r = 0; r < RADIX; ++r) output[r * L + gid] = mulp(x[r], phase_inv);
#endif
}
