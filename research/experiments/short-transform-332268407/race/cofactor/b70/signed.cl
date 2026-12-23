// Five radix-2^14 limbs, with a signed high limb. R = 2^70.
// For h=1 or 2 choose t in [-R*2^h/2,R*2^h/2) so that x^2+t*q is
// divisible by R*2^h. If |x|<q<R, then |(x^2+t*q)/(R*2^h)| < q.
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
    // One or two extra bits implement a digit 1 or 2 instead of 0 or 1.
    // At index 4, the two signed contributions can total -4*B^2 (B=2^14).
    // Bias by that amount here and undo it at index 5 before signed shifts.
    uint sign = 8192u << h;
    uint window = z[4] + (z[5]<<14);
    uint digit = ((window*inv & (2*sign-1)) ^ sign) - sign;
    z[5] += ((z[4]+digit*q[0]+(4u<<28)) >> 14) - (4u<<14);
    #pragma unroll
    for (int j=1; j<5; ++j) z[4+j] += digit*q[j];
    // From z[5] through z[8], -5*B^2 < z[i] < 10*B^2, including carries.
    #pragma unroll
    for (int i=0; i<4; ++i) {
        z[i+6] += ((z[i+5]+(5u<<28)) >> 14) - (5u<<14);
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
    // Read u=p+71 normally, keeping e=prefix(u)-1. On bit b,
    // the next e is 2e + (1+b). Thus every step divides by at least
    // 2R and allows any q<R. The last e is p+70 as before.
    uint recoded = p+71;
    initial = 1ul << (71 - (recoded >> bits));
    uint x[5] = {(uint)initial & MASK, (uint)(initial>>14) & MASK,
                 (uint)(initial>>28), 0, 0};
    // The final cancellation needs 16 low bits of q.
    uint inv = (3*(uint)lo) ^ 2;
    inv *= 2 - inv*(uint)lo;
    inv *= 2 - inv*(uint)lo;
    for (int i=bits-1; i>=0; --i)
        square(x,q,-inv,1+((recoded>>i)&1));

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
