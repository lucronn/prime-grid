// B=2^32, R=B^3. For 2^67 <= q < 2^78 use x < 3q, represented
// by (a,b,c) from least significant to most. For M in [0,R) chosen
// to cancel the three low words, y=(x^2+M*q)/R < q*(1+9/2^18).
// Both y and 2y fit the invariant, so only the last step normalizes.
inline ulong2 residue(uint p, ulong k, ulong initial, int bits) {
    ulong lo = (ulong)(uint)k * (2*p) + 1;
    ulong hi = (k >> 32) * (2*p) + (lo >> 32);
    uint q0 = (uint)lo, q1 = (uint)hi, q2 = (uint)(hi >> 32);
    uint inv = (3u*q0) ^ 2u;
    inv *= 2u - q0*inv;
    inv *= 2u - q0*inv;
    inv *= 2u - q0*inv;
    inv = -inv;

    // At each prefix u of p+95 we represent 2^(96-(u+1)) mod q.
    // Appending bit d requires one REDC square and a factor 2^(1-d).
    // A six-bit first prefix puts the initial power in the middle word.
    const uint code = p+95;
    bits = 26 - (int)clz(code);
    uint a = 0, b = 1u << (63u - (code >> bits)), c = 0;
    for (int i=bits-1; i>=0; --i) {
        // Each m_j cancels the current low word. Its contribution
        // to the next column is mul_hi(m_j,q0) plus one whenever the
        // low word is nonzero (equivalently m_j != 0 since q0 is odd).
        uint m0 = (a*a)*inv;
        ulong s1 = (ulong)mul_hi(a,a) + mul_hi(m0,q0) + (m0 != 0)
                 + 2ul*(a*b) + m0*q1;
        uint m1 = (uint)s1*inv;

        // Large products are split between adjacent columns. Products
        // involving c<3*2^14 or q2<2^14 fit whole, keeping each sum
        // below 2^51. In particular c*c fits in a single uint.
        uint twice = c+c;
        ulong s2 = (s1 >> 32) + 2ul*mul_hi(a,b) + mul_hi(m0,q1)
                 + mul_hi(m1,q0) + (m1 != 0)
                 + (ulong)twice*a + b*b + (ulong)m0*q2 + m1*q1;
        uint m2 = (uint)s2*inv;
        ulong s3 = (s2 >> 32) + mul_hi(b,b) + mul_hi(m1,q1)
                 + mul_hi(m2,q0) + (m2 != 0)
                 + (ulong)twice*b + (ulong)m1*q2 + m2*q1;
        ulong top = (s3 >> 32) + mul_hi(m2,q1) + (ulong)m2*q2 + c*c;

        uint shift = 1u - ((code >> i) & 1u);
        uint bottom = (uint)s3;
        top = (top << shift) + ((bottom >> 31) & shift);
        a = bottom << shift;
        b = (uint)top;
        c = (uint)(top >> 32);
    }
    ulong upper = ((ulong)c << 32) | b;
    #pragma unroll
    for (uint j=0; j<2; ++j) {
        if (upper > hi || (upper == hi && a >= q0)) {
            upper -= hi + (a < q0);
            a -= q0;
        }
    }
    return (ulong2)(a,upper);
}

__kernel void prime_powers(__global const ulong* input, __global ulong2* output,
                           uint p, ulong initial, int bits) {
    size_t i = get_global_id(0);
    output[i] = residue(p,input[i],initial,bits);
}
