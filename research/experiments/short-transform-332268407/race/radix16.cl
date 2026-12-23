// M332268407: replace the four 4-point levels in the middle pass with
// two 16-point levels. The 16th root 7^((P-1)/16) equals 2^156 mod P.
// Use 2^96 = -1 to implement every internal twiddle with shifts.
INLINE ulong power_twiddle(ulong a, uint k) {
    const uint exponent = (156u * k) % 192u;
    const uint shift = exponent % 96u;
    ulong y;
    if (shift == 0) {
        y = a;
    } else if (shift < 64) {
        y = reduce(a << shift, a >> (64 - shift));
    } else {
        const ulong low = (uint)(a << (shift - 64));
        y = mod_sub((low << 32) - low, a >> (96 - shift));
    }
    return exponent < 96 ? y : mod_sub(0, y);
}

INLINE ulong4 butterfly(ulong4 v, uint inverse) {
    if (inverse) v = v.s0213;
    ulong s = mod_add(v.s0, v.s2), d = mod_sub(v.s0, v.s2);
    ulong t = mod_add(v.s1, v.s3), u = mod_muli(mod_sub(v.s1, v.s3));
    ulong4 out = (ulong4)(mod_add(s,t), mod_sub(s,t), mod_add(d,u), mod_sub(d,u));
    return inverse ? out.s0312 : out;
}

INLINE void layer16(ulong *x, uint inverse) {
    // Each 4-point level uses bit-reversed frequency order [0,2,1,3].
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        if (inverse) {
            vstore4(butterfly(vload4(j, x), 1), j, x);
        } else {
            const ulong4 v = (ulong4)(x[j], x[4+j], x[8+j], x[12+j]);
            const ulong4 y = butterfly(v, 0);
            x[j] = y.s0; x[4+j] = y.s1; x[8+j] = y.s2; x[12+j] = y.s3;
        }
    }
    #pragma unroll
    for (uint hi = 1; hi < 4; ++hi) {
        const uint f = hi == 1 ? 2 : hi == 2 ? 1 : 3;
        #pragma unroll
        for (uint lo = 1; lo < 4; ++lo) {
            const uint k = f * lo;
            x[4*hi+lo] = power_twiddle(x[4*hi+lo], inverse ? 16 - k : k);
        }
    }
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        if (inverse) {
            const ulong4 v = (ulong4)(x[j], x[4+j], x[8+j], x[12+j]);
            const ulong4 y = butterfly(v, 1);
            x[j] = y.s0; x[4+j] = y.s1; x[8+j] = y.s2; x[12+j] = y.s3;
        } else {
            vstore4(butterfly(vload4(j, x), 0), j, x);
        }
    }
}

INLINE void transform256(__global ulong *reg, __global const ulong *roots,
                         __local ulong *tile, uint inverse) {
    const uint lane = get_local_id(0);
    const uint row = lane / 8, column = lane % 8;
    const uint group = get_group_id(0);
    const uint prefix = group / 128;
    const uint base = (prefix << 18) + (group % 128) * 8 + column;
    const uint early = prefix * 16;
    const uint late = (64 + 16 * prefix + row) * 16;
    const uint first = inverse ? late : early, last = inverse ? early : late;
    ulong x[16];
    #pragma unroll
    for (uint j = 0; j < 16; ++j) {
        const uint index = inverse ? 16 * row + j : 16 * j + row;
        x[j] = reg[base + index * 1024];
        if (!inverse && j) x[j] = mod_mul(x[j], roots[first + j]);
    }
    layer16(x, inverse);
    #pragma unroll
    for (uint j = 0; j < 16; ++j) {
        if (inverse && j) x[j] = mod_mul(x[j], roots[first + j]);
        tile[128 * j + lane] = x[j];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    #pragma unroll
    for (uint j = 0; j < 16; ++j) {
        x[j] = tile[128 * row + 8 * j + column];
        if (!inverse && j) x[j] = mod_mul(x[j], roots[last + j]);
    }
    layer16(x, inverse);
    #pragma unroll
    for (uint j = 0; j < 16; ++j) {
        if (inverse && j) x[j] = mod_mul(x[j], roots[last + j]);
        const uint index = inverse ? 16 * j + row : 16 * row + j;
        reg[base + index * 1024] = x[j];
    }
}

__kernel __attribute__((reqd_work_group_size(128, 1, 1)))
void forward16x16(__global ulong *reg, __global const ulong *root, ulong offset) {
    __local ulong tile[2048];
    transform256(reg + offset, root + 3 * N_SZ / 2, tile, 0);
}

__kernel __attribute__((reqd_work_group_size(128, 1, 1)))
void backward16x16(__global ulong *reg, __global const ulong *root, ulong offset) {
    __local ulong tile[2048];
    transform256(reg + offset, root + 3 * N_SZ / 2 + 1088 * 16, tile, 1);
}
