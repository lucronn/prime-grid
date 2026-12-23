// Three inverse columns, centered reconstruction and reduction in one group.
// Each of the first 1014 lanes emits one pair of rows per owned column.
constant uint rowsPerBlock = 1014;
constant uint stripWidth = UNIT_STRIP;
constant uint stripSlots = 2+stripWidth/8;

inline void checkColumn(threadgroup const uint *plane, device atomic_uint *failed,
                        uint b, uint tid) {
    // The last zero occupies the last slot of block three. The other
    // forty rows are entirely padding. Check only owned columns.
    if (tid < 40 && plane[4056+tid])
        atomic_store_explicit(failed, 1u, memory_order_relaxed);
    if (b == 4095 && tid == 40 && plane[4055])
        atomic_store_explicit(failed, 1u, memory_order_relaxed);
}

inline void unitInverse(threadgroup uint *first, threadgroup uint *second, thread uint4& q,
                        device const uint *slab0, device const uint *slab1, device const uint *slab2,
                        device const uint *roots0, device const uint *roots1, device const uint *roots2,
                        device atomic_uint *failed, uint b, uint tid, uint row, bool check) {
    field0::slabColumn(first, slab0, roots0, b, tid);
    if (check) checkColumn(first, failed, b, tid);
    field1::slabColumn(second, slab1, roots1, b, tid);
    if (check) checkColumn(second, failed, b, tid);
    if (tid < rowsPerBlock) {
        #pragma unroll
        for (uint j = 0; j < 4; ++j) q[j] = second[row+rowsPerBlock*j];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    field2::slabColumn(second, slab2, roots2, b, tid);
    if (check) checkColumn(second, failed, b, tid);
}

inline long4 unitShorten(thread Roll& state, threadgroup const uint *p, uint4 q,
                         threadgroup const uint *r, uint row, bool inner) {
    long4 terms;
    #pragma unroll
    for (uint j = 0; j < 4; ++j) {
        uint a = row+rowsPerBlock*j;
        Word x = (inner || j == 0 || j == 3) ? lift(p[a], q[j], r[a]) : Word{};
        terms[j] = rollShort(state.shortenState[j], x);
    }
    return terms;
}

inline long2 unitDigits(thread Roll& state, long4 pair, int offset, bool origin,
                        uint2 jitter, uint2 metadata, bool last, device const long4 *edge) {
    if (origin && uint(offset) < 20) pair += edge[offset];
    long2 theta(H);
    if (offset == -1) {
        theta.x = predecessor(metadata.x);
        theta.y = origin ? H : predecessor(metadata.y);
    } else if (offset >= 0) {
        uint2 level = (metadata >> uint(4*(offset & 7))) & 15u;
        theta.x = threshold(level.x, jitter.x);
        theta.y = last ? H : threshold(level.y, jitter.y);
    }
    return long2(rollDigit(state.carry[0], pair.x, pair.z, theta.x),
                 rollDigit(state.carry[1], pair.y, pair.w, theta.y));
}

// The midpoint crosses a four-row sector. Shift the second store
// by two rows so each 32-byte sector is filled once.
inline void unitStore(threadgroup long *temp, device long *digits, uint tid, uint b, long2 out) {
    bool active = tid < rowsPerBlock;
    if (active) temp[tid] = out.y;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (tid < 1016)
        digits[field0::slabDigitIndex(tid, b)] = active ? out.x : temp[tid-1014];
    if (tid < 1012)
        digits[field0::slabDigitIndex(tid+1016, b)] = temp[tid+2];
}

kernel void unitColumn(device const uint *slab0 [[buffer(0)]],
                       device const uint *slab1 [[buffer(1)]],
                       device const uint *slab2 [[buffer(2)]],
                       device const uint2 *table [[buffer(3)]],
                       device long *digits [[buffer(4)]],
                       device atomic_uint *failed [[buffer(5)]],
                       constant Args& args [[buffer(6)]],
                       constant long *u [[buffer(7)]],
                       device long4 *edge [[buffer(8)]],
                       device const uint *roots0 [[buffer(9)]],
                       device const uint *roots1 [[buffer(10)]],
                       device const uint *roots2 [[buffer(11)]],
                       uint group [[threadgroup_position_in_grid]],
                       uint tid [[thread_index_in_threadgroup]]) {
    // long storage allows the seam and output exchange to reuse one plane.
    threadgroup long temp[2048];
    threadgroup uint second[4096];
    threadgroup uint *first = reinterpret_cast<threadgroup uint *>(temp);
    const bool active = tid < rowsPerBlock;
    const bool origin = !group && !tid;
    uint start = group*stripWidth;
    uint base = group*stripSlots*1024+tid;
    uint2 jitter = active ? table[base] : uint2(0);
    uint2 metadata = active ? table[base+1024] : uint2(0);
    Roll state{};
    for (int offset = -13; offset < int(stripWidth); ++offset) {
        int index = int(start)+offset;
        uint b = uint(index) & 4095u;
        uint row = index < 0 ? (tid ? tid-1 : rowsPerBlock-1) : tid;
        uint4 q(0);
        unitInverse(first, second, q, slab0, slab1, slab2, roots0, roots1, roots2,
                    failed, b, tid, row, offset >= 0);
        long2 out(0);
        if (active) {
            if (offset >= 0 && !(offset & 7)) metadata = table[base+(2+uint(offset)/8)*1024];
            long4 terms = unitShorten(state, first, q, second, row, offset >= -5);
            long4 pair = rollTerms(state, terms, u, args.factor, offset >= -3);
            bool last = row == rowsPerBlock-1 && b == 4095;
            if (offset >= -3) out = unitDigits(state, pair, offset, origin, jitter, metadata, last, edge);
        }
        // Both inverse planes are no longer needed. The only lane that
        // writes corrections is also the only one that will read them.
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (offset == -1 && origin) rollSeam(state, u, args.factor, temp, edge);
        if (offset >= 0) unitStore(temp, digits, tid, b, out);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
}
