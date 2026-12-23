// The forward chain accepts loose inputs. Every branch except x[0]
// is multiplied by a root before use. Keep v1 and v3 canonical so the
// right inputs to loose_add and mod_sub are always below P.
INLINE void forward_sums(ulong2 *x, ulong2 a, ulong2 b, ulong2 c, ulong2 d) {
    const ulong2 v0 = loose_add2(a, c), v2 = mod_sub2(a, c);
    const ulong2 v1 = mod_add2(b, d), v3 = mod_muli2(mod_sub2(b, d));
    x[0] = loose_add2(v0, v1);
    x[1] = mod_sub2(v0, v1);
    x[2] = loose_add2(v2, v3);
    x[3] = mod_sub2(v2, v3);
}

INLINE void fwd4(ulong2 *x, ulong r, ulong2 tw) {
    forward_sums(x, x[0], mod_mul2(x[1], tw.s0), mod_mul2(x[2], r), mod_mul2(x[3], tw.s1));
}

INLINE void fwd4_0(ulong2 *x) {
    forward_sums(x, x[0], x[1], x[2], x[3]);
}

INLINE void fwd22(ulong2 *x, ulong2 r) {
    const ulong2 a = x[0], b = mod_mul2(x[1], r);
    x[0] = loose_add2(a, b);
    x[1] = mod_sub2(a, b);
}

// The inverse enters and leaves bck4 with canonical values. Only the
// final inverse stage bck4_0 may feed loose values to weight multiplication.
INLINE void bck4(ulong2 *x, ulong r, ulong2 tw) {
    const ulong2 v0 = mod_add2(x[0], x[1]), v1 = mod_sub2(x[0], x[1]);
    const ulong2 v2 = mod_add2(x[3], x[2]), v3 = mod_muli2(mod_sub2(x[3], x[2]));
    x[0] = mod_add2(v0, v2);
    x[1] = mod_mul2(loose_add2(v1, v3), tw.s0);
    x[2] = mod_mul2(mod_sub2(v0, v2), r);
    x[3] = mod_mul2(mod_sub2(v1, v3), tw.s1);
}

INLINE void bck4_0(ulong2 *x) {
    const ulong2 v0 = loose_add2(x[0], x[1]), v1 = mod_sub2(x[0], x[1]);
    const ulong2 v2 = mod_add2(x[3], x[2]), v3 = mod_muli2(mod_sub2(x[3], x[2]));
    x[0] = loose_add2(v0, v2);
    x[1] = loose_add2(v1, v3);
    x[2] = mod_sub2(v0, v2);
    x[3] = mod_sub2(v1, v3);
}

INLINE void bck22(ulong2 *x, ulong2 ri) {
    const ulong2 a = x[0], b = x[1];
    x[0] = mod_add2(a, b);
    x[1] = mod_mul2(mod_sub2(a, b), ri);
}

// Double the canonical product. Doubling a loose operand can overflow twice.
INLINE void loose_square(ulong2 *x, ulong r) {
    const ulong2 a = mod_sqr2(x[0]), b = mod_sqr2(x[1]);
    const ulong u = mod_mul(x[0].s0, x[0].s1);
    const ulong v = mod_mul(x[1].s0, x[1].s1);
    x[0] = (ulong2)(mod_add(a.s0, mod_mul(a.s1, r)), mod_add(u, u));
    x[1] = (ulong2)(mod_sub(b.s0, mod_mul(b.s1, r)), mod_add(v, v));
}
