// Trial factors q = 2 p m r + 1 below 2^68. In complement mode r must
// also be prime. In plain mode m=1 and only q is sieved.
#define WIDTH 8192
#define STEP 4620
#define MASK 16383u

// R=2^70, radix 2^14. All coefficients, including the multiples of q
// during reduction, are less than 10*2^28 + 2^18 < 2^32. An input
// x<2q gives x' < q + 4q^2/R < 2q.
inline void square(uint *x, const uint *q, uint inv, uint halve) {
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
    #pragma unroll
    for (int i=0; i<5; ++i) {
        uint t = (z[i]*inv) & MASK;
        z[i+1] += (z[i]+t*q[0]) >> 14;
        #pragma unroll
        for (int j=1; j<5; ++j) z[i+j] += t*q[j];
    }
    // If the result is odd, add q before dividing by two.
    uint add = 0u - (z[5] & halve);
    #pragma unroll
    for (int i=0; i<5; ++i) {
        z[i+5] += q[i] & add;
        if (i<4) z[i+6] += z[i+5] >> 14;
        x[i] = z[i+5] & MASK;
    }
    if (halve) {
        #pragma unroll
        for (int i=0; i<4; ++i) x[i] = (x[i] >> 1) | ((x[i+1] & 1) << 13);
        x[4] >>= 1;
    }
}

// Return the canonical residue 2^(-p) mod q for independent spot checks.
inline ulong2 residue(uint p, ulong k, ulong initial, int bits) {
    ulong lo = (ulong)(uint)k * (2*p) + 1;
    ulong hi = (k >> 32) * (2*p) + (lo >> 32);
    uint q[5] = {(uint)lo & MASK, (uint)(lo>>14) & MASK,
                 ((uint)(lo>>28) & 15) | (((uint)hi & 1023)<<4),
                 (uint)(hi>>10) & MASK, (uint)(hi>>24)};
    uint x[5] = {(uint)initial & MASK, (uint)(initial>>14) & MASK,
                 (uint)(initial>>28), 0, 0};
    uint inv = (3*q[0]) ^ 2;
    inv *= 2 - inv*q[0];
    inv *= 2 - inv*q[0];
    // For the prefix t of p+70, store 2^(70-t). Each Montgomery square
    // doubles t and the optional modular halving appends a set bit.
    for (int i=bits-1; i>=0; --i)
        square(x,q,-inv,((p+70)>>i)&1);
    uint a = x[0] + (x[1]<<14) + (x[2]<<28);
    ulong b = (x[2]>>4) + (x[3]<<10) + ((ulong)x[4]<<24);
    if (b>hi || (b==hi && a>=(uint)lo)) {
        b -= hi + (a < (uint)lo);
        a -= (uint)lo;
    }
    return (ulong2)(a,b);
}

// Reciprocal = floor(2^32/s) for the odd sieve prime s.
inline uint reduce(uint a, uint s, uint reciprocal) {
    uint t = a - mul_hi(a,reciprocal)*s;
    return t >= s ? t-s : t;
}

// Per block, r = start + STEP*i. The host splits small sieve primes
// over several lanes. Their lanes mark disjoint parts of the progression.
__kernel void screen(__global const ulong2 *blocks, __global const uint4 *strikes,
                     uint nstrikes, uint p, ulong initial, int bits,
                     __global uint4 *results, __global ulong *hits, __global uint *nhits,
                     __global ulong4 *checks, uint audit) {
    const uint lane = get_local_id(0);
    const uint group = get_group_id(0);
    const ulong2 block = blocks[group];
    const ulong start = block.x;
    const uint m = (uint)(block.y >> 32);
    const uint length = (uint)block.y;
    __local uint marked[WIDTH/32];
    __local ushort offsets[WIDTH];
    __local uint used;
    marked[lane] = 0;
    if (lane==0) used = 0;
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint i=lane; i<nstrikes; i+=256) {
        uint4 row = strikes[(m-1)*nstrikes+i];
        uint s = row.x & 65535;
        uint inv_step = row.x >> 16;
        uint target = row.z;
        if (target==0xffffffffu) continue;
        uint high = (uint)(start >> 32);
        uint rem = reduce((uint)start,s,row.y);
        rem = reduce(rem + high*(0u-row.y*s),s,row.y);
        uint offset = reduce((s+target-rem)*inv_step,s,row.y);
        uint first = offset + (row.w & 65535)*s;
        uint stride = (row.w >> 16)*s;
        for (uint j=first; j<length; j+=stride)
            atomic_or(marked+(j>>5),1u<<(j&31));
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    uint mask = ~marked[lane];
    uint base = lane*32;
    if (base>=length) mask=0;
    else if (base+32>length) mask &= (1u<<(length-base))-1;
    if (mask) {
        uint pos = atomic_add(&used,popcount(mask));
        while (mask) {
            uint bit = 31-clz(mask);
            offsets[pos++] = (ushort)(base+bit);
            mask ^= 1u<<bit;
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if (lane==0) results[group] = (uint4)(used,length,m,0);
    for (uint i=lane; i<used; i+=256) {
        ulong k = (start + STEP*(uint)offsets[i])*m;
        ulong2 value = residue(p,k,initial,bits);
        if (all(value==(ulong2)(1,0))) {
            uint pos = atomic_inc(nhits);
            if (pos<128) hits[pos]=k;
        }
        if (audit) checks[group*WIDTH+i] = (ulong4)(k,value.x,value.y,0);
    }
}
