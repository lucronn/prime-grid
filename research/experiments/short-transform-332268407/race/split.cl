// Specialization for M332268407. Replace backward64_0, the two carry passes,
// and the next forward64_0 with these two kernels. Only for scale-one squares.
// The caller supplies a separate scratch register and enqueues in order.
#if CHUNK64 != 8 || N_SZ != 16777216
#error "split carry requires the 64 x 8 outer transform of M332268407"
#endif

// A local row consists of CHUNK64 adjacent ulong2 pairs. Every four-digit
// group occupies two pairs. Rows are separated by N/64 digits globally.
INLINE uint split_group(uint tile, uint local_group) {
    const uint groups_per_row = CHUNK64 / 2;
    return tile * groups_per_row + local_group % groups_per_row
         + (local_group / groups_per_row) * (N_SZ / (64 * 4));
}

// Each centered digit fits in a signed 20-bit field. Even the conservative
// 2^46 bound for the carry fits in the upper 48 bits of the second word.
INLINE ulong2 split_pack(long4 digits, long carry_out) {
    const ulong4 bits = as_ulong4(digits) & 0xffffful;
    return (ulong2)(bits.s0 | (bits.s1 << 20) | (bits.s2 << 40) | (bits.s3 << 60),
                    (bits.s3 >> 4) | (as_ulong(carry_out) << 16));
}

INLINE long4 split_unpack(ulong2 packed) {
    const uint4 fields = (uint4)((uint)packed.s0, (uint)(packed.s0 >> 20),
                                (uint)(packed.s0 >> 40),
                                (uint)(packed.s0 >> 60) | ((uint)packed.s1 << 4));
    return convert_long4(as_int4(fields << 12) >> 12);
}

// Optional planar weights are the N inverse weights followed by the N
// forward weights, both in canonical digit order. This avoids fetching
// the unused half of the interleaved table in each of the two kernels.
INLINE ulong4 split_weights(__global const ulong *weight, uint group, uint inverse) {
#ifdef SPLIT_PLANAR
    return vload4(group, weight + (inverse ? 0u : N_SZ));
#else
    DECLARE_WEIGHT2();
    ulong2 pairs[4];
    LOAD_W2_4(pairs, group);
    return (ulong4)(pairs[0][inverse], pairs[1][inverse], pairs[2][inverse], pairs[3][inverse]);
#endif
}

__kernel ATTR_FB_64()
void split_back(__global ulong *reg, __global const ulong *root, __global const ulong *weight,
                __global const uchar *width, ulong offset, ulong scratch) {
    const uint s = 64 / 4, lm = LN_SZ_S5 - 1 - 4;
    DECLARE_VAR(64 / 4, CHUNK64);
    BACKWARD_64_80(CHUNK64);
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 values[4];
    loadl2(4, values, &X[i], 16 * CHUNK64);
    bck4_0(values);
    storel2(4, &X[i], 16 * CHUNK64, values);
    barrier(CLK_LOCAL_MEM_FENCE);

    __global ulong2 *packed = (__global ulong2 *)&reg[scratch];
    for (uint j = i; j < 32 * CHUNK64; j += 16 * CHUNK64) {
        const uint group = split_group(group_id, j);
        const ulong4 raw = (ulong4)(X[2 * j], X[2 * j + 1]);
        const long4 coef = lift_four(mod_mul4(raw, split_weights(weight, group, 1)));
        const uchar4 wd = vload4(group, width);
        long carry_out = 0;
        long4 digits;
        digits.s0 = centered_digit(coef.s0, wd.s0, &carry_out);
        digits.s1 = centered_digit(coef.s1, wd.s1, &carry_out);
        digits.s2 = centered_digit(coef.s2, wd.s2, &carry_out);
        digits.s3 = centered_digit(coef.s3, wd.s3, &carry_out);
        packed[group] = split_pack(digits, carry_out);
    }
}

__kernel ATTR_FB_64()
void split_forward(__global ulong *reg, __global const ulong *root, __global const ulong *weight,
                   __global const uchar *width, ulong offset, ulong scratch) {
    const uint s = 64 / 4, lm = LN_SZ_S5 - 1 - 4;
    DECLARE_VAR(64 / 4, CHUNK64);
    __global const ulong2 *packed = (__global const ulong2 *)&reg[scratch];
    for (uint j = i; j < 32 * CHUNK64; j += 16 * CHUNK64) {
        const uint group = split_group(group_id, j);
        const uint previous = (group - 1u) & (N_SZ / 4 - 1u);
        const long carry_in = as_long(packed[previous].s1) >> 16;
        const long4 digits = inject_carry(split_unpack(packed[group]), vload4(group, width), carry_in);
        const ulong4 weighted = mod_mul4(encode_four(digits), split_weights(weight, group, 0));
        X[2 * j] = weighted.s01;
        X[2 * j + 1] = weighted.s23;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 values[4];
    loadl2(4, values, &X[i], 16 * CHUNK64);
    fwd4_0(values);
    storel2(4, &X[i], 16 * CHUNK64, values);
    FORWARD_64_80(CHUNK64);
}
