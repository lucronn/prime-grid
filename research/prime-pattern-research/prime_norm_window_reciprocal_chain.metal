// Appended to the direct reciprocal reduction. Both transforms have
// SIDE * SIDE binary positions in each of the nine odd rows.
constant uint binaryLength = SIDE*SIDE;
constant ulong m31 = (1ul << 31)-1;
constant ulong m61 = (1ul << 61)-1;

inline uint pairAddress(uint i) {
    uint binary = i % binaryLength;
    return (i % 9)*binaryLength + (binary % SIDE)*SIDE + binary/SIDE;
}

inline long shiftedDigit(device const long *digits, uint n, uint i, uint s) {
    long d = i < n ? digits[i] : 0;
    if (!s || i > n) return d;
    long scale = 1l << s;
    long incoming = i ? (digits[i-1]*scale+H) >> 36 : 0;
    return ((d*scale+H) & (B-1))-H+incoming;
}

inline uint field31(long x) {
    long t = (x & long(m31)) + (x >> 31);
    if (t < 0) t += long(m31);
    if (t >= long(m31)) t -= long(m31);
    return uint(t);
}

inline ulong field61(long x) {
    return ulong(x < 0 ? x+long(m61) : x);
}

kernel void packSquare(device const long *digits [[buffer(0)]], constant Args& a [[buffer(1)]],
                       device uint2 *narrow [[buffer(2)]], device ulong2 *wide [[buffer(3)]],
                       uint i [[thread_position_in_grid]]) {
    uint address = pairAddress(i);
    long x = shiftedDigit(digits, 2*a.m, 2*i, a.bits/2);
    long y = shiftedDigit(digits, 2*a.m, 2*i+1, a.bits/2);
    narrow[address] = uint2(field31(x), field31(y));
    wide[address] = ulong2(field61(x), field61(y));
}

// x = small + v*(2^31-1). The inverse of 2^31-1 modulo 2^61-1
// is 2^31+1. Select v by parity before splitting at bit 32.
inline Word liftWord(uint small, ulong large, uint parity) {
    ulong d = large+m61-small;
    if (d >= m61) d -= m61;
    ulong r = d + (((d << 31) & m61) | (d >> 30));
    if (r >= m61) r -= m61;
    long v = long(r);
    if ((uint(r)^small^parity) & 1u) v -= long(m61);
    long lo = ((v & 1l) << 31) + long(small) - v;
    long hi = (v >> 1)+(lo >> 32);
    return {uint(lo), uint(hi), uint(hi >> 32)};
}

kernel void recoverSquare(device const long *digits [[buffer(0)]], constant Args& a [[buffer(1)]],
                          device const uint2 *narrow [[buffer(2)]],
                          device const ulong2 *wide [[buffer(3)]],
                          device Word *raw [[buffer(4)]], device atomic_uint *failed [[buffer(5)]],
                          uint i [[thread_position_in_grid]]) {
    uint position = pairAddress(i);
    uint2 x = narrow[position];
    ulong2 y = wide[position];
    if (i <= 2*a.m) {
        uint parity = uint(shiftedDigit(digits, 2*a.m, i, a.bits/2)) & 1u;
        raw[2*i] = liftWord(x.x, y.x, parity);
        if (i < 2*a.m) {
            raw[2*i+1] = liftWord(x.y, y.y, 0u);
            return;
        }
    }
    if ((i > 2*a.m && (x.x || y.x)) || x.y || y.y)
        atomic_store_explicit(failed, 1u, memory_order_relaxed);
}
