// For (P,R),(Q,T) after the forward butterfly, the first components
// are P^2+rR^2, Q^2-rT^2. Applying the inverse to their difference
// cancels r*ri, saving one general field multiplication per four words.
INLINE void end4(ulong2 *v, ulong r, ulong ri) {
    fwd22(v, (ulong2)(r));
    const ulong2 a = mod_sqr2(v[0]), b = mod_sqr2(v[1]);
    const ulong2 sum = mod_add2(a, b), diff = mod_sub2(a, b);
    const ulong u = mod_mul(v[0].s0, mod_add(v[0].s1, v[0].s1));
    const ulong z = mod_mul(v[1].s0, mod_add(v[1].s1, v[1].s1));
    v[0] = (ulong2)(mod_add(sum.s0, mod_mul(r, diff.s1)), mod_add(u, z));
    v[1] = (ulong2)(mod_add(mod_mul(ri, diff.s0), sum.s1), mod_mul(ri, mod_sub(u, z)));
}

// Even and odd lanes exchange just the two columns owned by the other lane.
__kernel ATTR_1024()
void paired1024(__global ulong *reg, __global const ulong *root, ulong offset) {
    DECLARE_VAR_1024();
    forward_4i(128, &X[i128], 128, &x[k128], r2[sj128], r4[sj128]);
    forward_4(32, &X[i32], r2[sj32], r4[sj32]);
    forward_4(8, &X[i8], r2[sj8], r4[sj8]);
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong2 v[4];
    loadl2(4, v, &X[i2], 2);
    fwd4(v, r2[sj2], r4[sj2]);
    const uint odd = id & 1u, keep = 2u * odd, send = keep ^ 2u, peer = i2 ^ 1u;
    X[i2 + 2 * send] = v[send];
    X[i2 + 2 * (send + 1)] = v[send + 1];
    barrier(CLK_LOCAL_MEM_FENCE);
    #pragma unroll
    for (uint col = 0; col < 2; ++col) {
        const uint remote = peer + 2 * (keep + col);
        ulong2 q[2];
        q[odd] = v[keep + col];
        q[odd ^ 1u] = X[remote];
        end4(q, r2[2*sj + col], r2i[2*sj + col]);
        // Only the current lane reads or writes this slot between barriers.
        v[keep + col] = q[odd];
        X[remote] = q[odd ^ 1u];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    v[send] = X[i2 + 2 * send];
    v[send + 1] = X[i2 + 2 * (send + 1)];
    bck4(v, r2i[sj2], r4i[sj2]);
    storel2(4, &X[i2], 2, v);
    backward_4(8, &X[i8], r2i[sj8], r4i[sj8]);
    backward_4(32, &X[i32], r2i[sj32], r4i[sj32]);
    backward_4o(128, &x[k128], 128, &X[i128], r2i[sj128], r4i[sj128]);
}

// One lane processes both rows. The transpose stays in private registers.
__kernel __attribute__((reqd_work_group_size(128,1,1)))
void private1024(__global ulong *reg, __global const ulong *root, ulong offset) {
    DECLARE_VAR_REG();
    __local ulong2 X[1024];
    const uint lane = get_local_id(0), group = get_group_id(0);
    const uint j = N_SZ / 8 + group * 256 + lane;
    const uint i32 = (lane / 32) * 128 + lane % 32;
    const uint i8 = (lane / 8) * 32 + lane % 8;
    const uint k = group * 1024 + lane;
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 128 + h;
        forward_4i(128, X + lane + 512*h, 128, x + k + 512*h, r2[t], r4[t]);
    }
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 32 + 4*h;
        forward_4(32, X + i32 + 512*h, r2[t], r4[t]);
    }
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 8 + 16*h;
        forward_4(8, X + i8 + 512*h, r2[t], r4[t]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    const uint root2 = N_SZ / 16 + id;
    ulong2 a[4], b[4];
    loadl2(4, a, X + 8*lane, 2);
    loadl2(4, b, X + 8*lane + 1, 2);
    fwd4(a, r2[root2], r4[root2]);
    fwd4(b, r2[root2], r4[root2]);
    #pragma unroll
    for (uint col = 0; col < 4; ++col) {
        ulong2 q[2] = {a[col], b[col]};
        const uint t = 4 * root2 + col;
        end4(q, r2[t], r2i[t]);
        a[col] = q[0];
        b[col] = q[1];
    }
    bck4(a, r2i[root2], r4i[root2]);
    bck4(b, r2i[root2], r4i[root2]);
    storel2(4, X + 8*lane, 2, a);
    storel2(4, X + 8*lane + 1, 2, b);
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 8 + 16*h;
        backward_4(8, X + i8 + 512*h, r2i[t], r4i[t]);
    }
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 32 + 4*h;
        backward_4(32, X + i32 + 512*h, r2i[t], r4i[t]);
    }
    #pragma unroll
    for (uint h = 0; h < 2; ++h) {
        const uint t = j / 128 + h;
        backward_4o(128, x + k + 512*h, 128, X + lane + 512*h, r2i[t], r4i[t]);
    }
}
