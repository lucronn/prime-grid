#include <metal_stdlib>
using namespace metal;

// p = 1 mod 2^21, so (2-p)*p = 1 mod 2^32. Reduction subtracts
// the multiple whose low word agrees, leaving two high words.
constant uint modulus = SCALAR_PRIME;
constant uint unity = uint((1ul << 32) % ulong(modulus));
constant uint squaredUnit = uint((ulong(unity)*unity) % ulong(modulus));

inline uint plusp(uint x, uint y) {
    uint sum = x+y;
    if (modulus < 0x80000000u) return min(sum, sum-modulus);
    return sum < x || sum >= modulus ? sum-modulus : sum;
}

inline uint minusp(uint x, uint y) {
    uint d = x-y;
    if (modulus < 0x80000000u) return min(d, d+modulus);
    return x < y ? d+modulus : d;
}

inline uint timesp(uint x, uint y) {
    uint q = (x*y)*(2u-modulus);
    return minusp(mulhi(x,y), mulhi(q,modulus));
}

inline uint scalarSquare(uint x) {
    return timesp(x, x);
}

inline uint encodeDigit(long digit) {
#if defined(MATCHED_CENTER)
    // One signed Montgomery reduction gives digit/R. All roots are
    // scaled by R, so after the square the lift receives N*C/R^3.
    uint hi = uint(ulong(digit) >> 32) + (digit < 0 ? modulus : 0u);
    uint correction = mulhi(uint(digit)*(2u-modulus), modulus);
    return minusp(hi, correction);
#else
    // The approximate quotient is low by at most one. Even for the
    // largest field, the remainder is below (1+1/32+2^-40)*p < 2^32.
    ulong x = abs(digit);
    uint q = uint((x*((1ul << 40)/ulong(modulus))) >> 40);
    uint reduced = uint(x)-q*modulus;
    if (reduced >= modulus) reduced -= modulus;
    if (digit < 0 && reduced) reduced = modulus-reduced;
    return timesp(reduced, squaredUnit);
#endif
}
