// Each group shares a prime q=2^25*k+1 across at most 127 bases.
// Tables encode Jacobi(1+2^25*k, odd(B)). At a genuine divisor
// Euler's criterion requires (B/q)=(-1)^k and reciprocity gives
// (B/q)=(q/odd(B)) since q=1 mod 8. Multiplicity in odd(B) matters.
#define LANES 128
#define MAX_HITS 512
__kernel void screen(__global const uint *ks, __global const uint4 *rows,
                     __global const uchar *symbols, uint n, uint filter,
                     __global uint *counts, __global uint2 *hits,
                     __global uint *hitCount, __global ulong *checks, uint audit) {
    uint lane=get_local_id(0);
    uint group=get_group_id(0);
    uint k=ks[group];
    ulong q=((ulong)k<<25)+1;
    __local uint selected[LANES];
    __local uint used;
    __local ulong reference;
    if (lane==0) used=0;
    if (audit) checks[group*LANES+lane]=~0ul;
    barrier(CLK_LOCAL_MEM_FENCE | CLK_GLOBAL_MEM_FENCE);
    if (lane<n) {
        uint4 row=rows[lane];
        uint r=k-mul_hi(k,row.z)*row.y;
        if (r>=row.y) r-=row.y;
        if (!filter || symbols[row.w+r]==(k&1))
            selected[atomic_inc(&used)]=lane;
    }
    barrier(CLK_LOCAL_MEM_FENCE);

    // Starting at B^2 and taking 23 Montgomery squares gives
    // B^(2^24) * R^(1-2^23). Lane zero computes the same scale on 1.
    // q=1 mod 2^25 implies q^(-1)=2-q mod 2^32.
    uint index=0;
    uint base=1;
    ulong x=1;
    if (lane<=used) {
        if (lane) {
            index=selected[lane-1]+1;
            base=rows[index-1].x;
            x=(ulong)base*base;
            if (x>=q) x%=q;  // Only for small positive controls
        }
        uint c=(uint)q, d=(uint)(q>>32);
        for (uint i=0; i<23; ++i) x=montgomery_square(x,c,d,2u-c,q);
        if (audit) checks[group*LANES+index]=x;
    }
    if (lane==0) {
        reference=q-x;
        counts[group]=used;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if (lane && lane<=used && x==reference) {
        uint slot=atomic_inc(hitCount);
        if (slot<MAX_HITS) hits[slot]=(uint2)(base,k);
    }
}
