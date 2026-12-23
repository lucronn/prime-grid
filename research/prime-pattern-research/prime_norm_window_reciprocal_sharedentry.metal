// Compile these helpers in each scalar field's namespace. Each half of
// scratch holds eight complete 512-point lines, one per adjacent b.
inline void sharedPair(threadgroup uint *scratch, device const uint *table,
                       uint slot, uint q, uint base, uint delta) {
    uint d = slot >> 3;
    uint plus = plusp(base, delta), minus = minusp(base, delta);
    if (q && d) plus = timesp(plus, slabWidthRoot(table, d*q, false));
    if (d) minus = timesp(minus, slabWidthRoot(table, d*(q+4), false));
    scratch[slot] = plus;
    scratch[4096+slot] = minus;
}

inline void sharedFinish(threadgroup uint *scratch, device uint *slab,
                         device const uint *table, uint q, uint b, uint tid) {
    #pragma unroll
    for (uint halfIndex = 0; halfIndex < 2; ++halfIndex) {
        threadgroup uint *line = scratch + 4096*halfIndex;
        slabBinary<8, true, false>(line, table, tid);
        #pragma unroll
        for (uint j = 0; j < 8; ++j) {
            uint slot = tid + 512*j;
            slab[slabIndex(q+4*halfIndex, b, slot >> 3)] = line[slot];
        }
    }
    // The next pair (or field) reuses both slices.
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

inline void sharedField(thread const uint *low, thread const uint *high, uint signs,
                        threadgroup uint *scratch, device uint *slab, device const uint *table,
                        uint b, uint tid) {
    // Only the first four inputs of each outer octet can be live.
    // Retain four residues per octet while emitting q and q+4 together.
    uint row[8][4];
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint x[4];
        #pragma unroll
        for (uint t = 0; t < 4; ++t) {
            uint index = 4*j+t;
            uint upper = (high[j] >> (8*t)) & 255u;
            // Sign-extend the high byte and the separate ninth bit.
            upper -= ((signs >> index) & 1u) << 8;
            x[t] = encodeDigit(as_type<long>((ulong(upper) << 32) | low[index]));
        }
        row[j][0] = x[0];
        row[j][1] = x[2];
        row[j][2] = plusp(x[1], x[3]);
        row[j][3] = minusp(x[1], x[3]);
        sharedPair(scratch, table, tid+512*j, 0, plusp(x[0], x[2]), row[j][2]);
    }
    sharedFinish(scratch, slab, table, 0, b, tid);

    const uint quarter = slabWidthRoot(table, 1024, false);
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint base = minusp(row[j][0], row[j][1]);
        sharedPair(scratch, table, tid+512*j, 2, base, timesp(quarter, row[j][3]));
    }
    sharedFinish(scratch, slab, table, 2, b, tid);

    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint f = timesp(uint(PRUNE_ALPHA), row[j][2]);
        uint g = timesp(uint(PRUNE_BETA), row[j][3]);
        uint rot = timesp(quarter, row[j][1]);
        sharedPair(scratch, table, tid+512*j, 1, plusp(row[j][0], rot), plusp(f, g));
        row[j][0] = minusp(row[j][0], rot);
        row[j][1] = minusp(f, g);
    }
    sharedFinish(scratch, slab, table, 1, b, tid);
    #pragma unroll
    for (uint j = 0; j < 8; ++j)
        sharedPair(scratch, table, tid+512*j, 3, row[j][0], row[j][1]);
    sharedFinish(scratch, slab, table, 3, b, tid);
}

kernel void sharedEnter(device const long *digits [[buffer(0)]],
                        device uint *slab0 [[buffer(1)]],
                        device uint *slab1 [[buffer(2)]],
                        device uint *slab2 [[buffer(3)]],
                        device const uint *table0 [[buffer(4)]],
                        device const uint *table1 [[buffer(5)]],
                        device const uint *table2 [[buffer(6)]],
                        uint group [[threadgroup_position_in_grid]],
                        uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint scratch[8192];
    uint b = group*8 + tid%8;
    // The recoded 16M digits fit in 41 signed bits. Keep 32 low words,
    // eight packed high-byte words and one sign mask across the fields.
    uint low[32], high[8], signs = 0;
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint d = tid/8 + 64*j;
        uint bytes = 0;
        #pragma unroll
        for (uint t = 0; t < 4; ++t) {
            uint pos = field0::slabDigitIndex(512*t+d, b);
            ulong x = pos < field0::slabDigits ? ulong(digits[pos]) : 0ul;
            low[4*j+t] = uint(x);
            bytes |= (uint(x >> 32) & 255u) << (8*t);
            signs |= uint(x >> 63) << (4*j+t);
        }
        high[j] = bytes;
    }
    field0::sharedField(low, high, signs, scratch, slab0, table0, b, tid);
    field1::sharedField(low, high, signs, scratch, slab1, table1, b, tid);
    field2::sharedField(low, high, signs, scratch, slab2, table2, b, tid);
}
