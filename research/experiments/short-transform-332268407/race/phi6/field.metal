#include <metal_stdlib>
using namespace metal;

constant uint Q [[function_constant(0)]];

// Each signed component is in [-L,L], L = (Q-1)/2. Change only the
// representative here, preserving any Montgomery scale.
inline uint2 canonicalQ(int2 x) {
    return as_type<uint2>(x) + select(uint2(0), uint2(Q), x < 0);
}

// x is centered and y is in [0,Q). The threshold y-L fits a signed int.
// Use unsigned arithmetic until the result is back in the centered range.
inline int2 subtractCanonicalQ(int2 x, uint2 y) {
    const int2 lower = as_type<int2>(y - (Q >> 1));
    const uint2 correction = select(uint2(0), uint2(Q), x < lower);
    return as_type<int2>(as_type<uint2>(x) - y + correction);
}

inline int2 minusQ(int2 x, int2 y) {
    return subtractCanonicalQ(x, canonicalQ(y));
}

inline int2 plusQ(int2 x, int2 y) {
    const uint2 b = canonicalQ(y);
    const int2 upper = as_type<int2>((Q >> 1) - b);
    const uint2 correction = select(uint2(0), uint2(Q), x > upper);
    return as_type<int2>(as_type<uint2>(x) + b - correction);
}

inline int2 timesI(int2 x) { return int2(-x.y, x.x); }
inline int2 conjQ(int2 x) { return int2(x.x, -x.y); }

// R=2^32. For |T| <= 2L^2 < L*R, the signed high word of T is centered.
// All three fields have 2^21 | (Q+1), hence Q^(-1) = -Q-2 mod R.
// With m = lo(T)*Q^(-1) mod R, T and mQ have identical low words.
// Compute (T-mQ)/R as signed hi(T) minus unsigned hi(mQ).
inline int2 reduceQ(long re, long im) {
    const ulong a = as_type<ulong>(re), b = as_type<ulong>(im);
    const uint2 lo = uint2(uint(a), uint(b));
    const int2 hi = as_type<int2>(uint2(uint(a >> 32), uint(b >> 32)));
    const uint2 m = lo * (0u - Q - 2u);
    return subtractCanonicalQ(hi, mulhi(m, uint2(Q)));
}

inline int2 productQ(int2 x, int2 y) {
    const long re = long(x.x)*y.x - long(x.y)*y.y;
    const long im = long(x.x)*y.y + long(x.y)*y.x;
    return reduceQ(re, im);
}

inline int2 squareQ(int2 x) {
    // |a|+|b| fits uint, and |a|-|b| fits int. Only two products are needed.
    const uint2 mag = uint2(abs(x));
    const long re = long(mag.x + mag.y) * (int(mag.x) - int(mag.y));
    const long xy = long(x.x)*x.y;
    return reduceQ(re, xy + xy);
}

inline int2 scaleQ(int2 x, int2 y) {
    return reduceQ(long(x.x)*y.x, long(x.y)*y.y);
}
