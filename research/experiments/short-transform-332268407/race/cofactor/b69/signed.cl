// Five radix-2^14 limbs, with a signed high limb. R = 2^70.
// For bit h choose t in [-R*2^h/2,R*2^h/2) so that x^2+t*q is
// divisible by R*2^h. If |x|<q<R/2, then |(x^2+t*q)/(R*2^h)| < q.
// Unsigned limb products retain two's complement negatives modulo 2^32.
// Only the shift boundaries below need the entire signed value.
inline void square(uint *x, const uint *q, uint inv, uint h) {
    uint z[10] = {
        x[0]*x[0],
        2*x[0]*x[1],
        2*x[0]*x[2] + x[1]*x[1],
        2*(x[0]*x[3] + x[1]*x[2]),
        2*(x[0]*x[4] + x[1]*x[3]) + x[2]*x[2],
        2*(x[1]*x[4] + x[2]*x[3]),
        2*x[2]*x[4] + x[3]*x[3],
        2*x[3]*x[4],
        x[4]*x[4], 0
    };
    // z[0..3] are nonnegative, at most eight products before carrying.
    #pragma unroll
    for (int i=0; i<4; ++i) {
        uint digit = (z[i]*inv) & MASK;
        z[i+1] += (z[i]+digit*q[0]) >> 14;
        #pragma unroll
        for (int j=1; j<5; ++j) z[i+j] += digit*q[j];
    }
    // One extra cancellation bit incorporates the bit of the exponent.
    // At index 4, the two signed contributions can total -2*B^2 (B=2^14).
    // Bias by that amount here and undo it at index 5 before signed shifts.
    uint sign = 8192u << h;
    uint window = z[4] + (z[5]<<14);
    uint digit = ((window*inv & (2*sign-1)) ^ sign) - sign;
    z[5] += ((z[4]+digit*q[0]+(2u<<28)) >> 14) - (2u<<14);
    #pragma unroll
    for (int j=1; j<5; ++j) z[4+j] += digit*q[j];
    // |z[5]| < 6.5*B^2 + 12*B; later entries are smaller.
    #pragma unroll
    for (int i=0; i<4; ++i) {
        z[i+6] += (uint)(as_int(z[i+5]) >> 14);
        x[i] = ((z[i+5] & MASK) | (z[i+6] << 14)) >> h & MASK;
    }
    x[4] = (uint)(as_int(z[9]) >> h);
}

inline ulong2 residue(uint p, ulong k, ulong initial, int bits) {
    ulong lo = (ulong)(uint)k * (2*p) + 1;
    ulong hi = (k >> 32) * (2*p) + (lo >> 32);
    uint q[5] = {(uint)lo & MASK, (uint)(lo>>14) & MASK,
                 ((uint)(lo>>28) & 15) | (((uint)hi & 1023)<<4),
                 (uint)(hi>>10) & MASK, (uint)(hi>>24)};
    uint x[5] = {(uint)initial & MASK, (uint)(initial>>14) & MASK,
                 (uint)(initial>>28), 0, 0};
    // The final cancellation needs 15 low bits of q, including bit 0 of q[1].
    uint inv = (3*(uint)lo) ^ 2;
    inv *= 2 - inv*(uint)lo;
    inv *= 2 - inv*(uint)lo;
    // If x represents 2^(70-prefix), a square advances the prefix to
    // 2*prefix+h. The last prefix p+70 yields 2^(-p).
    for (int i=bits-1; i>=0; --i)
        square(x,q,-inv,((p+70)>>i)&1);

    uint a = x[0] + (x[1]<<14) + (x[2]<<28);
    ulong b = (x[2]>>4) + (x[3]<<10) + ((ulong)(long)as_int(x[4])<<24);
    if (as_int(x[4])<0) {
        a += (uint)lo;
        b += hi + (a < (uint)lo);
    }
    return (ulong2)(a,b);
}

__kernel void prime_powers(__global const ulong* input, __global ulong2* output,
                           uint p, ulong initial, int bits) {
    size_t i = get_global_id(0);
    output[i] = residue(p,input[i],initial,bits);
}
