// The caller prepends montgomery_square. Both operations use R=2^64
// and inputs in [0,q), with q=1+2^25*k < 2^56.
inline ulong montgomery_multiply(ulong x, ulong y, uint c, uint d, uint inverse, ulong q) {
    uint a = (uint)x, b = (uint)(x >> 32);
    uint e = (uint)y, f = (uint)(y >> 32);
    // b,f < 2^24, so the cross products and low-word carry fit in 57 bits.
    ulong cross = (ulong)a*f + (ulong)b*e + mul_hi(a,e);
    uint mid = (uint)cross;
    ulong high = (ulong)b*f + (cross >> 32);

    // Subtract (u+2^32*t)*q to cancel both low words of x*y.
    uint u = a*e*inverse;
    ulong carry = (ulong)u*d + mul_hi(u,c);
    uint t = (mid - (uint)carry)*inverse;
    ulong correction = (ulong)t*d + mul_hi(t,c) + (carry >> 32) + (mid < (uint)carry);
    return high - correction + (high < correction ? q : 0ul);
}

inline uint join_bucket(ulong key) {
    uint folded = (uint)key ^ (uint)(key >> 32);
    return (folded * 2654435769u) >> 24;
}

// One 256-thread group per prime. The first 128 lanes own X and the
// second 128 own Y. Y[127]=1 supplies the common Montgomery scale C.
__kernel void screen(__global const uint *ks, __global const uint *axes,
                     __global uint2 *hits, __global uint *hitCount,
                     __global ulong *checks, uint audit) {
    const uint lane = get_local_id(0);
    const size_t group = get_group_id(0);
    const uint k = ks[group];
    const ulong q = ((ulong)k << 25) + 1;
    const uint c = (uint)q, d = (uint)(q >> 32);
    const uint inverse = 2u - c;
    __local ulong tree[256];
    __local ulong outside[128];
    __local ulong keys[128];
    __local uint head[256];
    __local uint link[128];

    // Every axis squared is below even the smallest control prime.
    // After 23 steps W(a)=a^(2^24)*C with C=R^(1-2^23) mod q.
    const uint axis = axes[lane];
    ulong w = (ulong)axis*axis;
    for (uint i = 0; i < 23; ++i)
        w = montgomery_square(w,c,d,inverse,q);
    if (audit) checks[group*512+lane] = w;
    head[lane] = 128u;
    if (lane >= 128) tree[lane] = w;
    if (lane == 255) outside[1] = q - montgomery_square(w,c,d,inverse,q);
    barrier(CLK_LOCAL_MEM_FENCE);

    // The root T is the Montgomery product of all 128 W(y).
    #pragma unroll
    for (uint width = 64; width > 0; width >>= 1) {
        if (lane < width) {
            uint i = width + lane;
            tree[i] = montgomery_multiply(tree[2*i],tree[2*i+1],c,d,inverse,q);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    // Starting with -C*C/R at the root, each child inherits its
    // parent's complement multiplied by the sibling subtree.
    #pragma unroll
    for (uint width = 2; width < 128; width <<= 1) {
        if (lane < width) {
            uint i = width + lane;
            outside[i] = montgomery_multiply(outside[i >> 1],tree[i ^ 1u],c,d,inverse,q);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }

    // Both keys contain 129 terms and 128 Montgomery divisions. All
    // other Y factors are units, so equality means (x*y)^(2^24) = -1.
    ulong key;
    if (lane < 128) {
        key = montgomery_multiply(w,tree[1],c,d,inverse,q);
    } else {
        key = montgomery_multiply(outside[lane >> 1],tree[lane ^ 1u],c,d,inverse,q);
        uint y = lane - 128;
        keys[y] = key;
        link[y] = atomic_xchg(&head[join_bucket(key)],y);
    }
    if (audit) checks[group*512+256+lane] = key;
    barrier(CLK_LOCAL_MEM_FENCE);

    // Publish every equal key, including repeated Y values and the pad.
    if (lane < 128) {
        for (uint y = head[join_bucket(key)]; y < 128; y = link[y]) {
            if (keys[y] == key) {
                uint slot = atomic_inc(hitCount);
                if (slot < 16384) hits[slot] = (uint2)(k,lane*128+y);
            }
        }
    }
}
