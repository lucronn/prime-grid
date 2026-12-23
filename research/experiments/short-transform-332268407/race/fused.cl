// Keep the outer inverse transform, carry and next forward transform on-chip.
// 16 columns of two words each. The left two columns repeat the preceding
// four digits so that an outgoing carry is available without a global pass.
__kernel __attribute__((reqd_work_group_size(256,1,1)))
void join64(__global ulong *reg, __global const ulong *root,
            __global const ulong *weight, __global const uchar *width,
            ulong offset, ulong output_offset) {
    ROOT_R2_DECL;
    ROOT_R2I_DECL;
    ROOT_R4_DECL;
    ROOT_R4I_DECL;
    const uint stride = N_SZ / 128;
    const uint lid = get_local_id(0);
    const uint row = lid / 16, col = lid % 16;
    const uint first = 14 * get_group_id(0);
    const uint pair = (first + col - 2) & (stride - 1);
    const uint index = row * 4 * stride + pair;
    const uint sj = 16 + row;
    const uint i4 = 4 * (row & ~3u) + (row % 4);
    __global const ulong2 *source = (__global const ulong2 *)(reg + offset);
    __global ulong2 *result = (__global ulong2 *)(reg + output_offset);
    __local ulong4 quad[512];
    __local ulong2 *X = (__local ulong2 *)quad;
    __local long carries[512];

    backward_4i(16, &X[col + 64 * row], stride, source + index, r2i[sj], r4i[sj]);
    backward_4(64, &X[col + 16 * i4], r2i[sj / 4], r4i[sj / 4]);
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 four[4];
    loadl2(4, four, &X[lid], 256);
    bck4_0(four);
    storel2(4, &X[lid], 256, four);
    barrier(CLK_LOCAL_MEM_FENCE);

    // Every group of four words starts with carry zero. The preceding
    // group's uncorrected carry enters only after this first decomposition.
    DECLARE_WEIGHT2();
    long4 digits[2];
    ulong4 forward_weights[2];
    uchar4 widths[2];
    #pragma unroll
    for (uint pass = 0; pass < 2; ++pass) {
        const uint t = lid + 256 * pass;
        const uint k = (t / 8) * (stride / 2) + ((first / 2 + t % 8 - 1) & (stride / 2 - 1));
        ulong2 w[4];
        LOAD_W2_4(w, k);
        forward_weights[pass] = (ulong4)(w[0].s0, w[1].s0, w[2].s0, w[3].s0);
        const ulong4 inv = (ulong4)(w[0].s1, w[1].s1, w[2].s1, w[3].s1);
        const long4 values = lift_four(mod_mul4(quad[t], inv));
        const uchar4 bits = ((__global const uchar4 *)width)[k];
        widths[pass] = bits;
        long c = 0;
        long4 d;
        d.s0 = centered_digit(values.s0, bits.s0, &c);
        d.s1 = centered_digit(values.s1, bits.s1, &c);
        d.s2 = centered_digit(values.s2, bits.s2, &c);
        d.s3 = centered_digit(values.s3, bits.s3, &c);
        digits[pass] = d;
        carries[t] = c;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    #pragma unroll
    for (uint pass = 0; pass < 2; ++pass) {
        const uint t = lid + 256 * pass;
        // At column zero the preceding four digits came from the previous
        // row, including the wrap from bit p to bit zero. Halo outputs are discarded.
        const uint from = (t - 1 - ((first == 0 && t % 8 == 1) ? 8 : 0)) & 511;
        const long4 d = inject_carry(digits[pass], widths[pass], carries[from]);
        quad[t] = mod_mul4(encode_four(d), forward_weights[pass]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    loadl2(4, four, &X[lid], 256);
    fwd4_0(four);
    storel2(4, &X[lid], 256, four);
    forward_4(64, &X[col + 16 * i4], r2[sj / 4], r4[sj / 4]);
    barrier(CLK_LOCAL_MEM_FENCE);
    if (col >= 2 && first + col - 2 < stride) {
        loadl2(4, four, &X[col + 64 * row], 16);
        fwd4(four, r2[sj], r4[sj]);
        storeg2(4, result + index, stride, four);
    }
}
