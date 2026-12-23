// Canonical components in GF(2^61 - 1)[i], with i^2 = -1.
constant ulong field61 = (1ul << 61) - 1ul;

inline ulong2 addp(ulong2 x, ulong2 y) {
    ulong2 sum = x + y;
    return min(sum, sum - field61);
}

inline ulong2 subp(ulong2 x, ulong2 y) {
    ulong2 diff = x - y;
    return min(diff, diff + field61);
}

inline ulong2 conjp(ulong2 x) {
    return ulong2(x.x, min(field61 - x.y, 0ul - x.y));
}

inline ulong2 four_times(ulong2 x) {
    return ((x << 2) & field61) | (x >> 59);
}

// Split the product at bit 61. One operand is below p, the other at
// most 2p. The middle sum fits in 63 bits and the result is below 3p.
inline ulong folded_product61(ulong x, ulong y) {
    uint xl = uint(x), xh = uint(x >> 32);
    uint yl = uint(y), yh = uint(y >> 32);
    ulong low = ulong(xl) * yl;
    ulong middle = ulong(xl) * yh + ulong(xh) * yl + (low >> 32);
    ulong bottom = ((middle << 32) & field61) | uint(low);
    ulong top = (ulong(xh) * yh << 3) + (middle >> 29);
    return bottom + top;
}

// A sum of two folded products is below 6p. One more fold leaves
// at most p+5, so one conditional subtraction gives a canonical value.
inline ulong2 finish61(ulong2 x) {
    ulong2 folded = (x & field61) + (x >> 61);
    return min(folded, folded - field61);
}

inline ulong2 scalep(ulong2 x, ulong y) {
    return finish61(ulong2(folded_product61(x.x, y), folded_product61(x.y, y)));
}

inline ulong2 mulp(ulong2 x, ulong2 y) {
    // Share (x.re + x.im) * y.re and bias the two differences by multiples of p.
    ulong common = folded_product61(x.x + x.y, y.x);
    ulong real = folded_product61(x.y, 2ul * field61 - y.x - y.y);
    ulong imag = folded_product61(x.x, field61 - y.x + y.y);
    return finish61(ulong2(real, imag) + common);
}
