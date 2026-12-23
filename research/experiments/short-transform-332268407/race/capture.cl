// Use the intermediate forward transform of X in both X^2 and bucket*X.
// The extra output has exactly the layout of forward_mul1024. Each slice
// writes a distinct offset in the flat register buffer.
__kernel ATTR_1024()
void square_capture(__global ulong *reg, __global const ulong *root,
                    ulong offset, ulong destination) {
    DECLARE_VAR_1024();
    __global ulong2 *spectrum = (__global ulong2 *)(reg + destination);
    forward_4i(128, &X[i128], 128, &x[k128], r2[sj128], r4[sj128]);
    forward_4(32, &X[i32], r2[sj32], r4[sj32]);
    forward_4(8, &X[i8], r2[sj8], r4[sj8]);
    forward_4(2, &X[i2], r2[sj2], r4[sj2]);

    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 v[4];
    loadl2(4, v, &X[i], 1);
    const ulong2 w = r2_2[sj], wi = r2i_2[sj];
    fwd22(&v[0], w.s0);
    fwd22(&v[2], w.s1);
    storeg2(4, &spectrum[k], 1, v);
    sqr22(&v[0], w.s0);
    sqr22(&v[2], w.s1);
    bck22(&v[0], wi.s0);
    bck22(&v[2], wi.s1);
    storel2(4, &X[i], 1, v);

    backward_4(2, &X[i2], r2i[sj2], r4i[sj2]);
    backward_4(8, &X[i8], r2i[sj8], r4i[sj8]);
    backward_4(32, &X[i32], r2i[sj32], r4i[sj32]);
    backward_4o(128, &x[k128], 128, &X[i128], r2i[sj128], r4i[sj128]);
}
