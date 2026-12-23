// R=2^64, B=2^32. Remove two words u,t from x^2 by subtraction
// of (u+tB)q. The low 64 bits vanish. Both remaining high halves
// are in [0,q), so at most one conditional addition is required.
inline ulong montgomery_square(ulong x, uint c, uint d, uint inverse, ulong q) {
    uint a = (uint)x;
    uint b = (uint)(x >> 32);
    uint top = mul_hi(a,a);
    ulong cross = (ulong)a*b;
    uint mid = top + 2*(uint)cross;
    ulong high = (ulong)b*b + (cross >> 31) + (mid < top);

    uint u = a*a*inverse;
    ulong carry = (ulong)u*d + mul_hi(u,c);
    uint t = (mid - (uint)carry)*inverse;
    ulong correction = (ulong)t*d + mul_hi(t,c) + (carry >> 32) + (mid < (uint)carry);
    return high - correction + (high < correction ? q : 0ul);
}

// All k in a shared block agree modulo 32. A later row requires
// 2^(gap+1) | k. For k=0 mod 32 include every remaining gap.
inline ulong2 residue(uint p, ulong k, ulong max_gap, int unused) {
    ulong q = (ulong)(2*p)*k+1;
    uint c = (uint)q;
    uint d = (uint)(q >> 32);
    uint inverse = (3*c)^2u;
    for (int j=0; j<3; ++j) inverse *= 2-c*inverse;

    uint low = (uint)k & 31;
    uint gap = (uint)max_gap;
    if (low) gap = min(gap, 30u-clz(low & (0u-low)));
    ulong exponent = ((ulong)p << gap) + 64;
    int bits = 58-clz(exponent);
    // At each prefix t of exponent maintain 2^(64-t) mod q.
    ulong x = 1ul << (64-(exponent >> bits));
    if (x >= q) x %= q;
    for (int i=bits-1; i>=0; --i) {
        x = montgomery_square(x,c,d,inverse,q);
        if ((exponent >> i) & 1)
            x = (x >> 1) + ((x & 1) ? (q >> 1)+1 : 0ul);
    }
    return (ulong2)((uint)x,x >> 32);
}
