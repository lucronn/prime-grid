// B=2^32, P=B^2-B+1. The upper limb of an addend below P is at
// most B-2, except for P-1 which has zero low limb. Thus its high
// limb plus carry never reaches B. One high-limb comparison suffices
// to detect either a wrap or a borrow when the RHS is below P.
INLINE ulong reduce(ulong lo, ulong hi) {
    const uint t = (uint)hi;
    const ulong biased = upsample(t, ~(uint)(hi >> 32)) - t;
    const ulong sum = lo + biased;
    const uint wrapped = (uint)(sum >> 32) < (uint)(lo >> 32);
    const ulong debit = sum < MOD_MP64 ? 0x1fffffffeul : MOD_MP64;
    return sum - (wrapped ? 0ul : debit);
}

INLINE ulong mod_add(ulong x, ulong y) {
    const ulong sum = x + y;
    const uint wrapped = (uint)(sum >> 32) < (uint)(x >> 32);
    return sum + ((wrapped | (sum >= MOD_P)) ? MOD_MP64 : 0u);
}

// x may be any word, y must be canonical. The result can be in [P,2^64).
INLINE ulong loose_add(ulong x, ulong y) {
    const ulong sum = x + y;
    return sum + ((uint)(sum >> 32) < (uint)(x >> 32) ? MOD_MP64 : 0u);
}

INLINE ulong2 loose_add2(ulong2 x, ulong2 y) {
    return (ulong2)(loose_add(x.s0, y.s0), loose_add(x.s1, y.s1));
}

INLINE ulong mod_sub(ulong x, ulong y) {
    const ulong diff = x - y;
    return diff - ((uint)(diff >> 32) > (uint)(x >> 32) ? MOD_MP64 : 0u);
}

// Add the two cross terms directly into limbs 1 and 2 of the product.
// Both terms are <= (B-1)^2, so the same high-limb carry test applies.
INLINE ulong mod_mul(ulong x, ulong y) {
    const uint a = (uint)x, b = (uint)(x >> 32);
    const uint c = (uint)y, d = (uint)(y >> 32);
    const ulong middle = upsample(b * d, mul_hi(a, c));
    const ulong u = middle + upsample(mul_hi(a, d), a * d);
    const ulong v = u + upsample(mul_hi(b, c), b * c);
    const uint carry1 = (uint)(u >> 32) < (uint)(middle >> 32);
    const uint carry2 = (uint)(v >> 32) < (uint)(u >> 32);
    const uint top = mul_hi(b, d) + carry1 + carry2;
    return reduce(upsample((uint)v, a * c), upsample(top, (uint)(v >> 32)));
}

INLINE ulong mod_sqr(ulong x) { return mod_mul(x, x); }
INLINE ulong mod_muli(ulong x) { return reduce(x << 48, x >> 16); }
