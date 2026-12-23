// Use two already transformed inputs. Linearity lets the product consume
// their difference directly at the center of the 1024-point transform.
__kernel ATTR_1024()
void trace_product(__global ulong *reg, __global const ulong *root,
                   ulong offset, ulong giant_offset, ulong baby_offset) {
    DECLARE_VAR_1024();
    __global const ulong2 *giant = (__global const ulong2 *)(reg + giant_offset);
    __global const ulong2 *baby = (__global const ulong2 *)(reg + baby_offset);
    forward_4i(128, &X[i128], 128, &x[k128], r2[sj128], r4[sj128]);
    forward_4(32, &X[i32], r2[sj32], r4[sj32]);
    forward_4(8, &X[i8], r2[sj8], r4[sj8]);
    forward_4(2, &X[i2], r2[sj2], r4[sj2]);
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 v[4], delta[4];
    loadl2(4, v, &X[i], 1);
    #pragma unroll
    for (uint j = 0; j < 4; ++j)
        delta[j] = mod_sub2(giant[k+j], baby[k+j]);
    mul_4(v, delta, r2_2[sj], r2i_2[sj]);
    storel2(4, &X[i], 1, v);
    backward_4(2, &X[i2], r2i[sj2], r4i[sj2]);
    backward_4(8, &X[i8], r2i[sj8], r4i[sj8]);
    backward_4(32, &X[i32], r2i[sj32], r4i[sj32]);
    backward_4o(128, &x[k128], 128, &X[i128], r2i[sj128], r4i[sj128]);
}

// A product and a normalized input share the same weight 2/N. For the
// trace recurrence subtract V_(n-1) before lifting. For spectral differences,
// use a sticky overflow flag in a word beyond the last block carry.
__kernel __attribute__((reqd_work_group_size(CWM_WG_SZ,1,1)))
void trace_carry(__global ulong *reg, __global ulong *carry,
                 __global const ulong *weight, __global const uchar *width,
                 ulong offset, ulong other) {
    const uint gid = get_global_id(0), lid = get_local_id(0);
    __global ulong4 *x = (__global ulong4 *)(reg + offset);
    const uchar4 wd = ((__global const uchar4 *)width)[gid];
    const ulong4 inverse = vload4(gid, weight);
    const ulong4 forward = vload4(gid, weight + N_SZ);
    ulong4 value = x[gid];
    if (other != ULONG_MAX) {
        const ulong4 previous = vload4(gid, reg + other);
        value = (ulong4)(mod_sub2(value.lo, previous.lo), mod_sub2(value.hi, previous.hi));
    }
    long4 coef = lift_four(mod_mul4(value, inverse));
    // For this exponent, |true coefficient| <= 2B < P. A wrapped lift
    // has magnitude >= P-2B > 2^58. Refuse it before adding any carries.
    if (other == ULONG_MAX && any((coef >> 58) != (coef >> 63))) {
        atomic_or((volatile __global uint *)(carry + N_SZ / 8), 1u);
        coef = (long4)(0);
    }
    long c = 0;
    long4 digits;
    digits.s0 = centered_digit(coef.s0, wd.s0, &c);
    digits.s1 = centered_digit(coef.s1, wd.s1, &c);
    digits.s2 = centered_digit(coef.s2, wd.s2, &c);
    digits.s3 = centered_digit(coef.s3, wd.s3, &c);
    __local long pending[CWM_WG_SZ];
    pending[lid] = c;
    barrier(CLK_LOCAL_MEM_FENCE);
    digits = inject_carry(digits, wd, lid == 0 ? 0 : pending[lid - 1]);
    x[gid] = mod_mul4(encode_four(digits), forward);
    if (lid == CWM_WG_SZ - 1)
        carry[gid == N_SZ / 4 - 1 ? 0 : gid / CWM_WG_SZ + 1] = as_ulong(c);
}
