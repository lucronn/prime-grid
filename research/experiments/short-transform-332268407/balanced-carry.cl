// Only for the 2^24-word transform of M332268407.
// Each convolution coefficient lies strictly between -MOD_P/2 and MOD_P/2.
INLINE long lift_centered(ulong x) {
    return as_long(x - (x > MOD_P / 2ul ? MOD_P : 0ul));
}

INLINE ulong encode_centered(long x) {
    return as_ulong(x) + (x < 0 ? MOD_P : 0ul);
}

INLINE long4 lift_four(ulong4 x) {
    return (long4)(lift_centered(x.s0), lift_centered(x.s1),
                   lift_centered(x.s2), lift_centered(x.s3));
}

INLINE ulong4 encode_four(long4 x) {
    return (ulong4)(encode_centered(x.s0), encode_centered(x.s1),
                    encode_centered(x.s2), encode_centered(x.s3));
}

INLINE long centered_digit(long x, uchar width, long *carry) {
    const long radix = 1L << width;
    const long biased = x + *carry + (radix >> 1);
    *carry = biased >> width;
    return (biased & (radix - 1)) - (radix >> 1);
}

INLINE long scaled_digit(long x, uint scale, uchar width, long *carry) {
    if (scale == 1u) return centered_digit(x, width, carry);
    // The full product 3*x may overflow a signed or unsigned 64-bit word.
    const long low = x & ((1L << width) - 1);
    const long result = centered_digit(low * (long)scale, width, carry);
    *carry += (x >> width) * (long)scale;
    return result;
}

INLINE long4 inject_carry(long4 x, uchar4 wd, long carry_in) {
    long4 out;
    out.s0 = centered_digit(x.s0, wd.s0, &carry_in);
    out.s1 = centered_digit(x.s1, wd.s1, &carry_in);
    out.s2 = centered_digit(x.s2, wd.s2, &carry_in);
    out.s3 = x.s3 + carry_in;
    return out;
}

__kernel __attribute__((reqd_work_group_size(CWM_WG_SZ, 1, 1)))
void carry_weight_mul_p1(__global ulong *restrict reg, __global ulong *restrict carry,
    __global const ulong *restrict const weight WEIGHT_EXTRA_ARGS,
    __global const uchar *restrict width, const uint scale, const reg_off_t offset)
{
    __global ulong4 *x = (__global ulong4 *)(&reg[offset]);
    DECLARE_WEIGHT2();
    const uint gid = (uint)get_global_id(0), lid = gid % CWM_WG_SZ;
    ulong2 w2[4]; LOAD_W2_4(w2, gid);
    const ulong4 w = (ulong4)(w2[0].s0, w2[1].s0, w2[2].s0, w2[3].s0);
    const ulong4 wi = (ulong4)(w2[0].s1, w2[1].s1, w2[2].s1, w2[3].s1);
    const uchar4 wd = ((__global const uchar4 *)width)[gid];
    const long4 coef = lift_four(mod_mul4(mod_mul4(x[gid], INV_N_2), wi));
    long c = 0;
    long4 d;
    d.s0 = scaled_digit(coef.s0, scale, wd.s0, &c);
    d.s1 = scaled_digit(coef.s1, scale, wd.s1, &c);
    d.s2 = scaled_digit(coef.s2, scale, wd.s2, &c);
    d.s3 = scaled_digit(coef.s3, scale, wd.s3, &c);
    __local long block_carries[CWM_WG_SZ];
    block_carries[lid] = c;
    barrier(CLK_LOCAL_MEM_FENCE);
    d = inject_carry(d, wd, lid == 0 ? 0 : block_carries[lid - 1]);
    x[gid] = mod_mul4(encode_four(d), w);
    if (lid == CWM_WG_SZ - 1)
        carry[gid == N_SZ / 4 - 1 ? 0 : gid / CWM_WG_SZ + 1] = as_ulong(c);
}

__kernel
void carry_weight_p2(__global ulong *restrict reg, __global const ulong *restrict carry,
    __global const ulong *restrict const weight WEIGHT_EXTRA_ARGS,
    __global const uchar *restrict width, const reg_off_t offset)
{
    __global ulong4 *x = (__global ulong4 *)(&reg[offset]);
    DECLARE_WEIGHT2();
    const uint gid = (uint)get_global_id(0), id = CWM_WG_SZ * gid;
    ulong2 w2[4]; LOAD_W2_4(w2, id);
    const ulong4 w = (ulong4)(w2[0].s0, w2[1].s0, w2[2].s0, w2[3].s0);
    const ulong4 wi = (ulong4)(w2[0].s1, w2[1].s1, w2[2].s1, w2[3].s1);
    const uchar4 wd = ((__global const uchar4 *)width)[id];
    const long4 d = lift_four(mod_mul4(x[id], wi));
    x[id] = mod_mul4(encode_four(inject_carry(d, wd, as_long(carry[gid]))), w);
}
