// The odd part is tiny compared with q. The reciprocal gives a quotient
// at most one too small. For odd part 1 the host stores just symbol zero.
inline uint direct_symbol(uint k, uint4 row, __global const uchar *symbols) {
    uint r = k - mul_hi(k, row.z) * row.y;
    if (r >= row.y) r -= row.y;
    return symbols[row.w + (row.z ? r : 0u)];
}

// One prime and up to 127 representative pairs per 128-thread group.
// Since q=1 mod 8, reciprocity gives (xy/q)=(q/odd(x))*(q/odd(y)).
__kernel void direct(__global const uint *ks, __global const uint4 *rows,
                     __global const uchar *symbols, __global const uint *pairs,
                     uint n, __global uint2 *hits, __global uint *hitCount,
                     __global uint *counts) {
    uint lane = get_local_id(0);
    uint group = get_group_id(0);
    uint groupsPerPrime = (n + 126u) / 127u;
    uint prime = group / groupsPerPrime;
    uint index = (group - prime * groupsPerPrime) * 127u + lane;
    uint k = ks[prime];
    ulong q = ((ulong)k << 25) + 1;
    __local uint2 selected[127];
    __local uint used;
    __local ulong reference;
    if (lane == 0) used = 0;
    barrier(CLK_LOCAL_MEM_FENCE);

    if (lane < 127 && index < n) {
        uint pair = pairs[index];
        uint4 x = rows[pair >> 7];
        uint4 y = rows[128 + (pair & 127)];
        uint sx = direct_symbol(k, x, symbols);
        uint sy = direct_symbol(k, y, symbols);
        if ((sx | sy) < 2 && (sx ^ sy) == (k & 1))
            selected[atomic_inc(&used)] = (uint2)(pair, x.x * y.x);
    }
    barrier(CLK_LOCAL_MEM_FENCE);

    // B^2 < 2^42 < q for the supplied axes. After 23 Montgomery squares
    // the common scale is R^(1-2^23). Lane zero computes it on base 1.
    uint pair = 0;
    ulong value = 1;
    if (lane <= used) {
        if (lane) {
            uint2 entry = selected[lane - 1];
            pair = entry.x;
            value = (ulong)entry.y * entry.y;
        }
        uint c = (uint)q, d = (uint)(q >> 32);
        for (uint i = 0; i < 23; ++i)
            value = montgomery_square(value, c, d, 2u - c, q);
    }
    if (lane == 0) {
        counts[group] = used;
        reference = q - value;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if (lane && lane <= used && value == reference) {
        uint slot = atomic_inc(hitCount);
        if (slot < 16384) hits[slot] = (uint2)(k, pair);
    }
}
