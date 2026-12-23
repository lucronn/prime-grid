// Write k = u*y + r, q = 2^25*k + 1 and f = 2^25*r + 1.
// The table stores m = -1/f mod y and D = (m*f+1)/y. For prime q>y,
// gcd(f,y)=1 and (m*q+1)/y = 2^25*m*u+D is the inverse in [1,q).
inline ulong joined_inverse(uint k, uint y, uint2 param,
                            __global const ulong *inverseTable) {
    // floor((2^32-1)/y) underestimates the quotient by at most one
    // after mul_hi. The padding y=1 uses entry zero of its own row.
    uint u = mul_hi(k,param.x);
    uint r = param.x ? k - u*y : 0u;
    if (r >= y) {
        r -= y;
        ++u;
    }
    ulong entry = inverseTable[param.y + r];
    uint m = (uint)(entry >> 40);
    ulong D = entry & ((1ul << 40) - 1ul);
    // m < y implies m*u <= k, so the product fits in a uint.
    return ((ulong)(m*u) << 25) + D;
}

// One group of 256 lanes per prime. The caller prepends
// montgomery_square and join_bucket from the product-tree implementation.
__kernel void inverted(__global const uint *ks, __global const uint *axes,
                       __global uint2 *hits, __global uint *hitCount,
                       __global ulong *checks, uint audit,
                       __global const uint2 *params, __global const ulong *inverseTable) {
    const uint lane = get_local_id(0);
    const size_t group = get_group_id(0);
    const uint k = ks[group];
    const ulong q = ((ulong)k << 25) + 1;
    const uint c = (uint)q, d = (uint)(q >> 32);
    __local ulong keys[128];
    __local uint head[256];
    __local uint link[128];
    head[lane] = 128u;

    uint axis = axes[lane];
    ulong w = axis;
    if (lane >= 128) {
        w = joined_inverse(k,axis,params[lane-128],inverseTable);
        if (audit) checks[group*512+256+lane] = w;
    }
    // Direct seeds give W(z)=z^L*R^(1-L), L=2^24. The common scale
    // cancels in W(x) = -W(y^(-1)) exactly when (x*y)^L = -1 mod q.
    for (uint i = 0; i < 24; ++i)
        w = montgomery_square(w,c,d,2u-c,q);
    if (audit) checks[group*512+lane] = w;
    barrier(CLK_LOCAL_MEM_FENCE);

    if (lane >= 128) {
        uint y = lane - 128;
        ulong key = q - w;
        keys[y] = key;
        link[y] = atomic_xchg(&head[join_bucket(key)],y);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if (lane < 128) {
        // Every Y index has its own link, including duplicate powers.
        for (uint y = head[join_bucket(w)]; y < 128; y = link[y]) {
            if (keys[y] == w) {
                uint slot = atomic_inc(hitCount);
                if (slot < 16384) hits[slot] = (uint2)(k,lane*128+y);
            }
        }
    }
}
