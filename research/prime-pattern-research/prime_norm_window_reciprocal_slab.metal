// Powers of omega^height, omega^4096 and omega, all scaled by R.
// In the square geometry the first two tables coincide.
#if defined(SIXTEEN)
constant uint slabHeight = 4096;
#if defined(ALIGNED_UNIT)
constant uint slabDigits = 2028u*4096u;
#else
constant uint slabDigits = 8304821;
#endif
#else
constant uint slabHeight = 4608;
constant uint slabDigits = 9227578;
#endif
#if defined(MATCHED_CENTER)
constant bool slabSkipUnity = true;
#else
constant bool slabSkipUnity = false;
#endif

inline uint slabWidthRoot(device const uint *table, uint index, bool inverse) {
    return table[(inverse ? 0u-index : index) & 4095u];
}

inline uint slabHeightRoot(device const uint *table, uint index, bool inverse) {
#if defined(SIXTEEN)
    return slabWidthRoot(table, index, inverse);
#else
    return table[4096 + (inverse && index ? 4608-index : index)];
#endif
}

inline uint slabPhase(device const uint *table, uint index, bool inverse) {
#if defined(SIXTEEN)
    uint power = (inverse ? 0u-index : index) & 0xffffffu;
    return timesp(table[4096 + (power & 4095u)], table[power >> 12]);
#else
    uint power = inverse && index ? 18874368-index : index;
    return timesp(table[8704 + (power & 4095u)], table[4096 + (power >> 12)]);
#endif
}

#if defined(PRUNE_OCTET)
// For w = omega^(N/8), the two extra constants are the Montgomery
// encodings of (w+w^3)/2 and (w-w^3)/2. Inversion negates only alpha.
template<bool Padded>
inline void slabOctet(thread uint *a, device const uint *table, bool inverse) {
    const uint alpha = inverse ? modulus-uint(PRUNE_ALPHA) : uint(PRUNE_ALPHA);
    const uint beta = uint(PRUNE_BETA);
    const uint quarter = slabWidthRoot(table, 1024, inverse);
    uint sums[4], diffs[4];
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        sums[j] = Padded ? a[j] : plusp(a[j], a[j+4]);
        diffs[j] = Padded ? a[j] : minusp(a[j], a[j+4]);
    }
    uint ac = plusp(sums[0], sums[2]), bd = plusp(sums[1], sums[3]);
    uint da = minusp(sums[0], sums[2]), db = minusp(sums[1], sums[3]);
    uint turn = timesp(quarter, db);
    a[0] = plusp(ac, bd);
    a[4] = minusp(ac, bd);
    a[2] = plusp(da, turn);
    a[6] = minusp(da, turn);

    uint f = timesp(alpha, Padded ? bd : plusp(diffs[1], diffs[3]));
    uint g = timesp(beta, Padded ? db : minusp(diffs[1], diffs[3]));
    uint rot = timesp(quarter, diffs[2]);
    uint pos = plusp(diffs[0], rot), neg = minusp(diffs[0], rot);
    uint left = plusp(f, g), right = minusp(f, g);
    a[1] = plusp(pos, left);
    a[5] = minusp(pos, left);
    a[3] = plusp(neg, right);
    a[7] = minusp(neg, right);
}

inline void slabEight(thread uint *a, device const uint *table, bool inverse) {
    slabOctet<false>(a, table, inverse);
}
#else
inline void slabFour(thread uint& a, thread uint& b, thread uint& c, thread uint& d,
                     uint quarter) {
    uint ac = plusp(a, c), bd = plusp(b, d);
    uint x = minusp(a, c), y = timesp(minusp(b, d), quarter);
    a = plusp(ac, bd);
    b = plusp(x, y);
    c = minusp(ac, bd);
    d = minusp(x, y);
}

inline void slabEight(thread uint *a, device const uint *table, bool inverse) {
    uint quarter = slabWidthRoot(table, 1024, inverse);
    slabFour(a[0], a[2], a[4], a[6], quarter);
    slabFour(a[1], a[3], a[5], a[7], quarter);
    uint even[4] = {a[0], a[2], a[4], a[6]};
    uint odd[4] = {a[1], timesp(a[3], slabWidthRoot(table, 512, inverse)),
                   timesp(a[5], quarter), timesp(a[7], slabWidthRoot(table, 1536, inverse))};
    #pragma unroll
    for (uint k = 0; k < 4; ++k) {
        a[k] = plusp(even[k], odd[k]);
        a[k+4] = minusp(even[k], odd[k]);
    }
}
#endif

#if defined(SIXTEEN)
// b=e+512s, k the low three frequency bits. Store the two G and
// four J factors for each width frequency in scratch.
inline void slabMixedEight(threadgroup uint *scratch, device const uint *table,
                           uint group, uint tid, bool inverse) {
#if defined(ALIGNED_UNIT)
    const uint frequencies = 8;
#else
    const uint frequencies = 4;
#endif
    const uint groupsPerQ = 512/frequencies;
    if (tid < 6*frequencies) {
        uint u = group/groupsPerQ + 8*((group%groupsPerQ)*frequencies + tid/6);
        uint slot = tid%6;
        uint step = slot < 2 ? 1024 : 512;
        uint k = slot < 2 ? slot : slot-2;
        scratch[tid] = slabPhase(table, step*(u+4096*k), inverse);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

inline void slabFirstEight(thread uint *a, device const uint *table, uint u, uint e, bool inverse) {
    uint low = slabPhase(table, u*e, inverse);
    uint high = slabPhase(table, u*(e+2048), inverse);
    #pragma unroll
    for (uint i = 0; i < 4; ++i) {
        uint x = inverse ? a[i] : timesp(a[i], low);
        uint y = inverse ? a[i+4] : timesp(a[i+4], high);
        uint sum = plusp(x, y), diff = minusp(x, y);
        a[i] = inverse ? timesp(sum, low) : sum;
        a[i+4] = inverse ? timesp(diff, high) : diff;
    }
}

inline void slabLastEight(thread uint *a, threadgroup const uint *mixed, bool inverse) {
    uint out[8];
    #pragma unroll
    for (uint k = 0; k < 4; ++k) {
        // The first two butterflies placed frequency bits 0 and 1
        // in bits 2 and 1 respectively. Bit 0 still holds s mod 2.
        uint i = (k%2)*4 + (k & 2u);
        uint x = inverse ? a[k] : a[i];
        uint y = inverse ? a[k+4] : timesp(a[i+1], mixed[2+k]);
        out[inverse ? i : k] = plusp(x, y);
        uint diff = minusp(x, y);
        out[inverse ? i+1 : k+4] = inverse ? timesp(diff, mixed[2+k]) : diff;
    }
    #pragma unroll
    for (uint k = 0; k < 8; ++k) a[k] = out[k];
}

inline void slabTwistedEight(thread uint *a, device const uint *table,
                             threadgroup const uint *mixed, uint u, uint e, bool inverse) {
    if (inverse) slabLastEight(a, mixed, true);
    else slabFirstEight(a, table, u, e, false);
    #pragma unroll
    for (uint j = 0; j < 2; ++j) {
        uint phase = mixed[j];
        #pragma unroll
        for (uint i = 4*j; i < 4*j+2; ++i) {
            uint x = a[i], y = inverse ? a[i+2] : timesp(a[i+2], phase);
            a[i] = plusp(x, y);
            uint diff = minusp(x, y);
            a[i+2] = inverse ? timesp(diff, phase) : diff;
        }
    }
    if (inverse) slabFirstEight(a, table, u, e, true);
    else slabLastEight(a, mixed, false);
}
#else
// With z^2 = -1-z, a three-point butterfly needs one scalar product.
inline void slabThree(thread uint& a, thread uint& b, thread uint& c, uint z) {
    uint sum = plusp(a, plusp(b, c));
    uint delta = timesp(minusp(b, c), z);
    uint first = plusp(minusp(a, c), delta);
    c = minusp(minusp(a, b), delta);
    b = first;
    a = sum;
}

inline void slabTransposeNine(thread uint *a) {
    uint t = a[1]; a[1] = a[3]; a[3] = t;
    t = a[2]; a[2] = a[6]; a[6] = t;
    t = a[5]; a[5] = a[7]; a[7] = t;
}

#if defined(PRUNE_PHASE)
// b=e+512(i+3t), k=j+3h. Apply omega^(u(e+1536t)) once per
// triplet at the boundary. The remaining mixed factor belongs
// between the two radix-three butterflies and is independent of e.
inline void slabOuterPhase(thread uint *a, device const uint *table, uint u, uint e, bool inverse) {
    #pragma unroll
    for (uint t = 0; t < 3; ++t) {
        uint phase = slabPhase(table, u*(e+1536*t), inverse);
        #pragma unroll
        for (uint i = 0; i < 3; ++i) a[i+3*t] = timesp(a[i+3*t], phase);
    }
}

inline void slabTwistedNine(thread uint *a, device const uint *table,
                            threadgroup const uint *mixed, bool inverse) {
    uint z = slabHeightRoot(table, 1536, inverse);
    #pragma unroll
    for (uint r = 0; r < 3; ++r) slabThree(a[r], a[r+3], a[r+6], z);
    // Forward has i+3j after transforming t; inverse has j+3i
    // after transforming h. The i=0 factors are all unity.
    #pragma unroll
    for (uint i = 1; i <= 2; ++i) {
        #pragma unroll
        for (uint j = 0; j < 3; ++j) {
            uint pos = inverse ? j+3*i : i+3*j;
            a[pos] = timesp(a[pos], mixed[(i-1)*3+j]);
        }
    }
    #pragma unroll
    for (uint r = 0; r < 9; r += 3) slabThree(a[r], a[r+1], a[r+2], z);
    slabTransposeNine(a);
}
#else
inline void slabNine(thread uint *a, device const uint *table, bool inverse) {
    uint z = slabHeightRoot(table, 1536, inverse);
    #pragma unroll
    for (uint i = 0; i < 3; ++i) slabThree(a[i], a[i+3], a[i+6], z);
    uint w = slabHeightRoot(table, 512, inverse);
    uint w2 = slabHeightRoot(table, 1024, inverse);
    a[4] = timesp(a[4], w);
    a[5] = timesp(a[5], w2);
    a[7] = timesp(a[7], w2);
    a[8] = timesp(a[8], slabHeightRoot(table, 2048, inverse));
    #pragma unroll
    for (uint j = 0; j < 9; j += 3) slabThree(a[j], a[j+1], a[j+2], z);
    // The first butterfly provides the low frequency digit.
    slabTransposeNine(a);
}
#endif
#endif

#if defined(MATCHED_CENTER)
inline uint slabDouble(uint value) {
    return plusp(value, value);
}

// Eight times the cyclic square. The two residues modulo z^4-1 and
// z^4+1 each carry a factor of four, so recombination needs no division.
inline void slabCenter(thread uint *x) {
    uint e[4], o[4];
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        e[j] = plusp(x[j], x[j+4]);
        o[j] = slabDouble(minusp(x[j], x[j+4]));
    }
    uint p = plusp(e[0], e[2]), q = minusp(e[0], e[2]);
    uint r = plusp(e[1], e[3]), s = minusp(e[1], e[3]);
    uint total = scalarSquare(plusp(p, r)), diff = scalarSquare(minusp(p, r));
    uint even = plusp(total, diff), odd = minusp(total, diff);
    uint u = slabDouble(timesp(plusp(q, s), minusp(q, s)));
    uint v = slabDouble(slabDouble(timesp(q, s)));
    uint cyclic[4] = {plusp(even, u), plusp(odd, v), minusp(even, u), minusp(odd, v)};

    uint a = o[0], b = o[1], c = o[2], d = o[3];
    uint ac = plusp(a, c), bd = plusp(b, d);
    uint ab = timesp(a, b), cd = timesp(c, d);
    uint negative[4] = {
        minusp(timesp(ac, minusp(a, c)), slabDouble(timesp(b, d))),
        slabDouble(minusp(ab, cd)),
        plusp(timesp(bd, minusp(b, d)), slabDouble(timesp(a, c))),
        slabDouble(minusp(minusp(timesp(ac, bd), ab), cd))
    };
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        x[j] = plusp(cyclic[j], negative[j]);
        x[j+4] = minusp(cyclic[j], negative[j]);
    }
}
#endif

#if defined(ALIGNED_UNIT)
// Both a warp of consecutive d at fixed q and a warp of four d by
// eight q use all 32 banks. Adding 64*k preserves the bank.
inline uint slabColumnSlot(uint d, uint q) {
    return 8*d + (q ^ ((d/4)%8));
}

// The staged inverse scatters eight v by four b, then gathers four d
// by eight b. Row bits 1 and 2 toggle line bits 3 and 2 respectively.
inline uint slabStagedSlot(uint pos, uint line) {
    return 16*pos + (line ^ ((pos & 2u) << 2) ^ (pos & 4u));
}

template<uint Lines>
inline uint slabInverseSlot(uint pos, uint line, bool middle) {
    // Between exchanges the step-one read takes rows 8*d+k. Fold
    // bits of d into the low row bits to separate their banks.
    if (middle) return Lines*(pos ^ ((pos/8)%(32/Lines))) + line;
    return Lines == 8 ? slabColumnSlot(pos, line) : slabStagedSlot(pos, line);
}
#endif

// Each of Lines independent 512-point transforms uses 64 lanes.
// Move the next octal frequency digit behind the low Step slots,
// or undo that permutation on the inverse. All lanes take every fence.
template<uint Lines, uint Step, bool Inverse, bool WidthInverse = false>
inline void slabExchange(threadgroup uint *scratch, device const uint *table, uint tid) {
    uint d = tid / Lines, line = tid % Lines;
    uint column = d - d % Step;
#if defined(PRUNE_PHASE)
    const bool rotate = column != 0;
#else
    const bool rotate = true;
#endif
    uint base = 8*column + d % Step;
    uint a[8];
    if (tid < Lines*64) {
        #pragma unroll
        for (uint k = 0; k < 8; ++k) {
            uint pos = Inverse ? base + Step*k : d + 64*k;
            uint slot = pos*Lines + line;
#if defined(ALIGNED_UNIT)
            if (WidthInverse) slot = slabInverseSlot<Lines>(pos, line, Step == 1);
#endif
            a[k] = scratch[slot];
            if (Inverse && k && rotate) a[k] = timesp(a[k], slabWidthRoot(table, 8*column*k, true));
        }
        slabEight(a, table, Inverse);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (tid < Lines*64) {
        #pragma unroll
        for (uint k = 0; k < 8; ++k) {
            uint pos = Inverse ? d + 64*k : base + Step*k;
            if (!Inverse && k && rotate) a[k] = timesp(a[k], slabWidthRoot(table, 8*column*k, false));
            uint slot = pos*Lines + line;
#if defined(ALIGNED_UNIT)
            if (WidthInverse) slot = slabInverseSlot<Lines>(pos, line, Step == 8);
#endif
            scratch[slot] = a[k];
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

template<uint Lines, bool Forward, bool Backward>
inline void slabBinary(threadgroup uint *scratch, device const uint *table, uint tid) {
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (Forward) {
        slabExchange<Lines, 1, false>(scratch, table, tid);
        slabExchange<Lines, 8, false>(scratch, table, tid);
    }
    // The final octet belongs to a single lane in both directions.
    if (tid < Lines*64) {
        uint a[8];
        #pragma unroll
        for (uint k = 0; k < 8; ++k) a[k] = scratch[tid + 64*Lines*k];
#if defined(MATCHED_CENTER)
        if (Forward && Backward) slabCenter(a);
        else slabEight(a, table, Backward);
#else
        if (Forward) slabEight(a, table, false);
        if (Forward && Backward) {
            #pragma unroll
            for (uint k = 0; k < 8; ++k) a[k] = scalarSquare(a[k]);
        }
        if (Backward) slabEight(a, table, true);
#endif
        #pragma unroll
        for (uint k = 0; k < 8; ++k) scratch[tid + 64*Lines*k] = a[k];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (Backward) {
        slabExchange<Lines, 8, true, !Forward>(scratch, table, tid);
        slabExchange<Lines, 1, true, !Forward>(scratch, table, tid);
    }
}

inline uint slabDigitIndex(uint a, uint b) {
#if defined(ALIGNED_UNIT)
    // Four rows of a single column occupy one aligned 32-byte sector.
    return ((a/4)*slabHeight + b)*4 + a%4;
#else
    return a*slabHeight + b;
#endif
}

// Group eight neighboring b so a store of u=q+8v has layout
// [q][b/8][v][b%8].
inline uint slabIndex(uint q, uint b, uint v) {
    return ((q*(slabHeight/8) + (b >> 3))*512 + v)*8 + (b & 7u);
}

inline uint slabPostHeightIndex(uint q, uint b, uint v) {
#if defined(ALIGNED_UNIT)
    // Transpose only the group's own 8-by-8 tile, making consecutive
    // v available to an inverse at a single column b.
    return (((q*512 + b/8)*64 + v/8)*8 + b%8)*8 + v%8;
#else
    return slabIndex(q, b, v);
#endif
}

inline uint slabHeightRow(uint tid, uint j) {
#if defined(ALIGNED_UNIT)
    return (tid/32)*8 + 2*((tid/8)%4) + (j/2)*256 + j%2;
#else
    return (tid/32)*8 + tid%8 + j*256;
#endif
}

#if defined(ALIGNED_UNIT)
// Invert a single b using one 4096-word plane and 1024 lanes. The
// caller fences scratch before reuse across fields and adjacent columns.
inline void slabColumn(threadgroup uint *scratch, device const uint *slab,
                       device const uint *table, uint b, uint tid) {
    uint row[8];
    if (tid < 512) {
        // Each warp takes four complete eight-v sectors for each k.
        // Perform the first inverse octet before staging any words.
        uint q = tid/64, d = tid%64;
        #pragma unroll
        for (uint k = 0; k < 8; ++k)
            row[k] = slab[slabPostHeightIndex(q, b, d+64*k)];
        slabEight(row, table, true);
        #pragma unroll
        for (uint k = 0; k < 8; ++k)
            scratch[slabColumnSlot(d+64*k, q)] = row[k];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    slabExchange<8, 8, true, true>(scratch, table, tid);
    slabExchange<8, 1, true, true>(scratch, table, tid);
    if (tid < 512) {
        #pragma unroll
        for (uint q = 0; q < 8; ++q) {
            uint value = scratch[slabColumnSlot(tid, q)];
            if (q && tid) value = timesp(value, slabWidthRoot(table, tid*q, true));
            row[q] = value;
        }
        slabEight(row, table, true);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (tid < 512) {
        #pragma unroll
        for (uint t = 0; t < 8; ++t) scratch[512*t+tid] = row[t];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
}
#endif

kernel void slabEnter(device const long *digits [[buffer(0)]],
                      device uint *slab [[buffer(1)]],
                      device const uint *table [[buffer(3)]],
                      uint group [[threadgroup_position_in_grid]],
                      uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint scratch[16*512];
    uint b = group*8 + tid%8;
    uint row[4][8];
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        uint d = tid/8 + j*128;
        // The upper half is all padding, so only four loads are needed.
        #pragma unroll
        for (uint t = 0; t < 4; ++t) {
            uint pos = slabDigitIndex(512*t+d, b);
            row[j][t] = pos < slabDigits ? encodeDigit(digits[pos]) : 0u;
            row[j][t+4] = 0u;
        }
#if defined(PRUNE_OCTET)
        slabOctet<true>(row[j], table, false);
#else
        slabEight(row[j], table, false);
#endif
    }
    #pragma unroll
    for (uint q = 0; q < 8; q += 2) {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        #pragma unroll
        for (uint j = 0; j < 4; ++j) {
            uint d = tid/8 + j*128;
            #pragma unroll
            for (uint z = 0; z < 2; ++z) {
                uint value = row[j][q+z];
                if (q+z && (!slabSkipUnity || d))
                    value = timesp(value, slabWidthRoot(table, d*(q+z), false));
                scratch[d*16 + 8*z + tid%8] = value;
            }
        }
        slabBinary<16, true, false>(scratch, table, tid);
        #pragma unroll
        for (uint j = 0; j < 4; ++j) {
            uint v = tid/8 + j*128;
            #pragma unroll
            for (uint z = 0; z < 2; ++z)
                slab[slabIndex(q+z, b, v)] = scratch[v*16 + 8*z + tid%8];
        }
    }
}

kernel void slabSquare(device uint *slab [[buffer(1)]],
                       device const uint *table [[buffer(3)]],
                       uint group [[threadgroup_position_in_grid]],
                       uint tid [[thread_index_in_threadgroup]]) {
#if defined(ALIGNED_UNIT)
    const uint radix = 8, batch = 2, frequencies = 8;
    uint lane = tid%8;
#elif defined(SIXTEEN)
    const uint radix = 8, batch = 4, frequencies = 4;
    uint lane = (tid >> 3) & 3u;
#else
    const uint radix = 9, batch = 3, frequencies = 4;
    uint lane = (tid >> 3) & 3u;
#endif
    const uint lines = frequencies*batch, rows = frequencies/2;
    const uint groupsPerQ = 512/frequencies;
    threadgroup uint scratch[lines*512];
    uint q = group/groupsPerQ;
    uint v = (group%groupsPerQ)*frequencies + lane;
    uint u = q + 8*v;
#if defined(SIXTEEN)
    slabMixedEight(scratch, table, group, tid, false);
#elif defined(PRUNE_PHASE)
    // Four width frequencies, six nontrivial (i,j) pairs, two signs.
    threadgroup uint mixed[48];
    if (tid < 48) {
        uint slot = tid % 24;
        uint frequency = q + 8*((group%128)*4 + slot/6);
        uint i = 1 + (slot%6)/3, j = slot%3;
        mixed[tid] = slabPhase(table, 512*i*(frequency+4096*j), tid >= 24);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
#endif
    uint row[rows][radix];
#if defined(ALIGNED_UNIT)
    // Each warp fetches 32 aligned uint2 pairs covering all 64 words
    // of one tile before the first exchange barrier.
    #pragma unroll
    for (uint j = 0; j < rows; j += 2) {
        uint e = slabHeightRow(tid, j);
        #pragma unroll
        for (uint s = 0; s < radix; ++s) {
            uint start = slabIndex(q, e+512*s, v);
            uint2 pair = *reinterpret_cast<device const uint2 *>(slab + start);
            row[j][s] = pair.x;
            row[j+1][s] = pair.y;
        }
        slabTwistedEight(row[j], table, scratch+lane*6, u, e, false);
        slabTwistedEight(row[j+1], table, scratch+lane*6, u, e+1, false);
    }
#else
    #pragma unroll
    for (uint j = 0; j < rows; ++j) {
        uint e = slabHeightRow(tid, j);
        #pragma unroll
        for (uint s = 0; s < radix; ++s) {
            uint b = e + s*512;
#if defined(SIXTEEN) || defined(PRUNE_PHASE)
            row[j][s] = slab[slabIndex(q, b, v)];
#else
            row[j][s] = timesp(slab[slabIndex(q, b, v)], slabPhase(table, u*b, false));
#endif
        }
#if defined(SIXTEEN)
        slabTwistedEight(row[j], table, scratch+lane*6, u, e, false);
#elif defined(PRUNE_PHASE)
        slabOuterPhase(row[j], table, u, e, false);
        slabTwistedNine(row[j], table, mixed+lane*6, false);
#else
        slabNine(row[j], table, false);
#endif
    }
#endif
    #pragma unroll
    for (uint k = 0; k < radix; k += batch) {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        #pragma unroll
        for (uint j = 0; j < rows; ++j) {
            uint e = slabHeightRow(tid, j);
            #pragma unroll
            for (uint z = 0; z < batch; ++z) {
                uint value = row[j][k+z];
                if (k+z && (!slabSkipUnity || e))
                    value = timesp(value, slabHeightRoot(table, e*(k+z), false));
                scratch[e*lines + frequencies*z + lane] = value;
            }
        }
        slabBinary<lines, true, true>(scratch, table, tid);
        #pragma unroll
        for (uint j = 0; j < rows; ++j) {
            uint e = slabHeightRow(tid, j);
            #pragma unroll
            for (uint z = 0; z < batch; ++z) {
                uint value = scratch[e*lines + frequencies*z + lane];
                if (k+z && (!slabSkipUnity || e))
                    value = timesp(value, slabHeightRoot(table, e*(k+z), true));
                row[j][k+z] = value;
            }
        }
    }
#if defined(SIXTEEN)
    // Wait for all reads of the last binary batch before reusing its
    // first 6*frequencies words. slabMixedEight fences the reciprocal table.
    threadgroup_barrier(mem_flags::mem_threadgroup);
    slabMixedEight(scratch, table, group, tid, true);
#endif
    #pragma unroll
    for (uint j = 0; j < rows; ++j) {
        uint e = slabHeightRow(tid, j);
#if defined(SIXTEEN)
        slabTwistedEight(row[j], table, scratch+lane*6, u, e, true);
#elif defined(PRUNE_PHASE)
        slabTwistedNine(row[j], table, mixed+24+lane*6, true);
        slabOuterPhase(row[j], table, u, e, true);
#else
        slabNine(row[j], table, true);
#endif
        #pragma unroll
        for (uint s = 0; s < radix; ++s) {
            uint b = e + s*512;
#if defined(SIXTEEN) || defined(PRUNE_PHASE)
            slab[slabPostHeightIndex(q, b, v)] = row[j][s];
#else
            slab[slabIndex(q, b, v)] = timesp(row[j][s], slabPhase(table, u*b, true));
#endif
        }
    }
}

kernel void slabLeave(device const uint *slab [[buffer(1)]],
                      device uint *result [[buffer(2)]],
                      device const uint *table [[buffer(3)]],
                      uint group [[threadgroup_position_in_grid]],
                      uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint scratch[16*512];
    uint b = group*8 + tid%8;
    uint row[4][8];
    #pragma unroll
    for (uint q = 0; q < 8; q += 2) {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        #pragma unroll
        for (uint j = 0; j < 4; ++j) {
#if defined(ALIGNED_UNIT)
            // Four complete sectors in post-height [b%8][v%8] order.
            uint v = 8*(tid/64) + tid%8 + j*128;
            uint col = (tid/8)%8;
            #pragma unroll
            for (uint z = 0; z < 2; ++z)
                scratch[slabStagedSlot(v, 8*z+col)] = slab[slabPostHeightIndex(q+z, group*8+col, v)];
#else
            uint v = tid/8 + j*128;
            #pragma unroll
            for (uint z = 0; z < 2; ++z)
                scratch[v*16 + 8*z + tid%8] = slab[slabPostHeightIndex(q+z, b, v)];
#endif
        }
        slabBinary<16, false, true>(scratch, table, tid);
        #pragma unroll
        for (uint j = 0; j < 4; ++j) {
            uint d = tid/8 + j*128;
            #pragma unroll
            for (uint z = 0; z < 2; ++z) {
#if defined(ALIGNED_UNIT)
                uint value = scratch[slabStagedSlot(d, 8*z + tid%8)];
#else
                uint value = scratch[d*16 + 8*z + tid%8];
#endif
                if (q+z && (!slabSkipUnity || d))
                    value = timesp(value, slabWidthRoot(table, d*(q+z), true));
                row[j][q+z] = value;
            }
        }
    }
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        uint d = tid/8 + j*128;
        slabEight(row[j], table, true);
        #pragma unroll
        for (uint t = 0; t < 8; ++t)
            result[(512*t + d)*slabHeight + b] = row[j][t];
    }
}
