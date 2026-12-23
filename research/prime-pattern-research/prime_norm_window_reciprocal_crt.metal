// Append to prime_norm_window_reciprocal_metal.metal for its Word layout.
// R = 2^32. Each modulus is 1 mod 2^21, so its inverse mod R is 2-m.
inline uint crtReduce(uint lo, uint hi, uint m) {
    uint correction = mulhi(lo*(2u-m), m);
    return hi-correction+(hi < correction ? m : 0u);
}

inline uint crtMul(uint x, uint y, uint m) {
    return crtReduce(x*y, mulhi(x, y), m);
}

constant uint scalarLiveCount = 4u*4613789u-1u;

// Only for live indices. Parity comes from the original input row.
inline Word scalarCoefficient(uint x, uint y, uint z, device const long *digits, uint i) {
    // Garner digits a,b,c give a + p*b + p*q*c in [0,p*q*r).
    // Fuse the input scale and inverse prefix into the first product.
    // D = 18874368 and the prefix is 1, p or p*q respectively.
    const uint p = 2113929217u, q = 2095054849u, r = 4076863489u;
#if defined(MATCHED_CENTER)
    // Signed word reduction gives D*R^-3 on exit. Use R^4/(D*prefix).
    const uint firstScale = 2054988889u, secondScale = 1812227989u, thirdScale = 3690684184u;
#else
    // Ordinary encoding gives D*R on exit. Use 1/(D*prefix).
    const uint firstScale = 2113929105u, secondScale = 12321u, thirdScale = 3055406659u;
#endif
    uint a = crtMul(x, firstScale, p);
    uint b = crtMul(y, secondScale, q) + crtMul(a, 1163919133u, q); // -R/p mod q
    if (b >= q) b -= q;
    uint pairLo = p*b+a;
    uint pairHi = mulhi(p, b)+uint(pairLo < a);
    uint scaledPair = crtReduce(pairLo, pairHi, r);
    uint known = crtMul(scaledPair, 2727790962u, r); // R^2/(p*q) mod r
    uint third = crtMul(z, thirdScale, r);
    uint c = third-known+(third < known ? r : 0u);

    // Outside this interval |raw|/(p*q) < floor(r/2), so c cannot
    // tie the threshold. All off-diagonal terms occur twice.
    bool negative = c > r/2u;
    if (i >= 7646845u && i <= 10808309u) {
        uint parity = (i & 1u) ? 0u : uint(digits[i/2u]) & 1u;
        negative = ((a ^ b ^ c ^ parity) & 1u) != 0u;
    }

    // Add the two-word pair to c*(p*q), propagating the two middle
    // carries separately. Use an unsigned three-word subtraction for
    // the negative lift, leaving the exact two's-complement bit pattern.
    const uint pqLo = 0xfae00001u, pqHi = 0x3d764000u;
    uint lo = pqLo*c+pairLo;
    uint carry = mulhi(pqLo, c)+uint(lo < pairLo);
    uint extra = pairHi+carry;
    uint mid = pqHi*c+extra;
    uint hi = mulhi(pqHi, c)+uint(extra < pairHi)+uint(mid < extra);
    uint mask = 0u-uint(negative);
    uint subLo = 0xede00001u & mask;
    uint subMid = (0x2b98e001u & mask)+uint(lo < subLo);
    uint subHi = (0x3a573ec1u & mask)+uint(mid < subMid);
    return {lo-subLo, mid-subMid, hi-subHi};
}

kernel void scalarLift(device const uint *fieldP [[buffer(0)]],
                       device const uint *fieldQ [[buffer(1)]],
                       device const uint *fieldR [[buffer(2)]],
                       device const long *digits [[buffer(3)]],
                       device Word *raw [[buffer(4)]],
                       device atomic_uint *failed [[buffer(5)]],
                       uint i [[thread_position_in_grid]]) {
    uint x = fieldP[i], y = fieldQ[i], z = fieldR[i];
    if (i >= scalarLiveCount) {
        if (x | y | z) atomic_store_explicit(failed, 1u, memory_order_relaxed);
        if (i < scalarLiveCount+2u) raw[i] = {0u, 0u, 0u};
        return;
    }
    raw[i] = scalarCoefficient(x, y, z, digits, i);
}

kernel void scalarPadding(device const uint *fieldP [[buffer(0)]],
                          device const uint *fieldQ [[buffer(1)]],
                          device const uint *fieldR [[buffer(2)]],
                          device atomic_uint *failed [[buffer(5)]],
                          uint gid [[thread_position_in_grid]]) {
    if (gid >= (18u << 20)-scalarLiveCount) return;
    uint i = scalarLiveCount+gid;
    if (fieldP[i] | fieldQ[i] | fieldR[i])
        atomic_store_explicit(failed, 1u, memory_order_relaxed);
}
