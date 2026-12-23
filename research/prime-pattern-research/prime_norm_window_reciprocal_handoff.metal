// The first dispatch handles odd strips. Each hands its final state to
// the following even strip and its first 13 shortened samples to the
// preceding one. All records are written before the second dispatch.
constant uint handoffHead = 13;
constant uint handoffWords = 33+6*handoffHead;
constant uint handoffPitch = 1024;

// The word-major layout allows each warp to transfer contiguous words.
// Serialize each member explicitly so Roll's alignment adds no padding.
inline void saveTail(device uint *record, thread const Roll& state) {
    #pragma unroll
    for (uint j = 0; j < 6; ++j) {
        ulong x = j < 4 ? state.shortenState[j] : state.carry[j-4];
        record[2*j*handoffPitch] = uint(x);
        record[(2*j+1)*handoffPitch] = uint(x >> 32);
    }
    #pragma unroll
    for (uint j = 0; j < 16; ++j) record[(12+j)*handoffPitch] = state.low[j];
    #pragma unroll
    for (uint j = 0; j < 5; ++j) record[(28+j)*handoffPitch] = state.high[j];
}

inline void loadTail(thread Roll& state, device const uint *record) {
    #pragma unroll
    for (uint j = 0; j < 6; ++j) {
        ulong x = ulong(record[2*j*handoffPitch]) | (ulong(record[(2*j+1)*handoffPitch]) << 32);
        if (j < 4) state.shortenState[j] = x;
        else state.carry[j-4] = x;
    }
    #pragma unroll
    for (uint j = 0; j < 16; ++j) state.low[j] = record[(12+j)*handoffPitch];
    #pragma unroll
    for (uint j = 0; j < 5; ++j) state.high[j] = record[(28+j)*handoffPitch];
}

// Four signed values each use a 32-bit low word and a ten-bit code.
// Codes 0..512 are positive extensions and 1023 denotes -1.
inline void saveHead(device uint *record, uint index, long4 terms) {
    device uint *slot = record+(33+6*index)*handoffPitch;
    #pragma unroll
    for (uint j = 0; j < 4; ++j) slot[j*handoffPitch] = uint(terms[j]);
    #pragma unroll
    for (uint j = 0; j < 2; ++j) {
        uint a = uint(terms[2*j] >> 32) & 1023u;
        uint b = uint(terms[2*j+1] >> 32) & 1023u;
        slot[(4+j)*handoffPitch] = a | (b << 10);
    }
}

inline long4 loadHead(device const uint *record, uint index, thread Roll& state) {
    device const uint *slot = record+(33+6*index)*handoffPitch;
    long4 terms;
    #pragma unroll
    for (uint j = 0; j < 2; ++j) {
        uint code = slot[(4+j)*handoffPitch];
        terms[2*j] = rollDecode(slot[2*j*handoffPitch], code & 1023u);
        terms[2*j+1] = rollDecode(slot[(2*j+1)*handoffPitch], code >> 10);
    }
    // The stored shorteners started at zero. Feeding two zeros through
    // the real incoming state adds precisely the two missing contributions.
    // This replay stops before we ever need the outgoing raw state.
    if (index < 2) {
        Word zero{};
        #pragma unroll
        for (uint j = 0; j < 4; ++j) terms[j] += rollShort(state.shortenState[j], zero);
    }
    return terms;
}

kernel void unitLead(device const uint *slab0 [[buffer(0)]],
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
                     device uint *records [[buffer(12)]],
                     uint group [[threadgroup_position_in_grid]],
                     uint tid [[thread_index_in_threadgroup]]) {
    threadgroup long temp[2048];
    threadgroup uint second[4096];
    threadgroup uint *first = reinterpret_cast<threadgroup uint *>(temp);
    bool active = tid < rowsPerBlock;
    uint strip = 2*group+1;
    uint base = strip*stripSlots*1024+tid;
    uint2 jitter = active ? table[base] : uint2(0);
    uint2 metadata(0);
    device uint *record = records+group*handoffWords*handoffPitch+tid;
    Roll state{};
    for (uint j = 0; j < stripWidth; ++j) {
        uint b = strip*stripWidth+j;
        uint4 q(0);
        unitInverse(first, second, q, slab0, slab1, slab2, roots0, roots1, roots2,
                    failed, b, tid, tid, true);
        long2 out(0);
        if (active) {
            long4 terms = unitShorten(state, first, q, second, tid, true);
            if (j < handoffHead) saveHead(record, j, terms);
            // At j=10 the two-sample shortener and eight-sample tap
            // history are exact. Three more samples settle both carries.
            long4 pair = rollTerms(state, terms, u, args.factor, j >= 10);
            if (j && !(j & 7)) metadata = table[base+(2+j/8)*1024];
            if (j >= 10) {
                bool last = tid == rowsPerBlock-1 && b == field0::slabHeight-1;
                out = unitDigits(state, pair, int(j), false, jitter, metadata, last, edge);
            }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (j >= handoffHead) unitStore(temp, digits, tid, b, out);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (active) saveTail(record, state);
}

kernel void unitFollow(device const uint *slab0 [[buffer(0)]],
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
                       device const uint *records [[buffer(12)]],
                       uint group [[threadgroup_position_in_grid]],
                       uint tid [[thread_index_in_threadgroup]]) {
    threadgroup long temp[2048];
    threadgroup uint second[4096];
    threadgroup uint *first = reinterpret_cast<threadgroup uint *>(temp);
    bool active = tid < rowsPerBlock;
    bool origin = !group && !tid;
    uint start = 2*group*stripWidth;
    uint base = 2*group*stripSlots*1024+tid;
    uint2 jitter = active ? table[base] : uint2(0);
    uint2 metadata(0);
    Roll state{};
    if (active) {
        uint previous = group ? group-1 : field0::slabHeight/(2*stripWidth)-1;
        uint row = group ? tid : (tid ? tid-1 : rowsPerBlock-1);
        loadTail(state, records+previous*handoffWords*handoffPitch+row);
    }
    if (!group) {
        if (origin) rollSeam(state, u, args.factor, temp, edge);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    for (uint j = 0; j < stripWidth; ++j) {
        uint b = start+j;
        uint4 q(0);
        unitInverse(first, second, q, slab0, slab1, slab2, roots0, roots1, roots2,
                    failed, b, tid, tid, true);
        long2 out(0);
        if (active) {
            if (!(j & 7)) metadata = table[base+(2+j/8)*1024];
            long4 terms = unitShorten(state, first, q, second, tid, true);
            long4 pair = rollTerms(state, terms, u, args.factor, true);
            out = unitDigits(state, pair, int(j), origin, jitter, metadata, false, edge);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        unitStore(temp, digits, tid, b, out);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    // Each even strip and its right neighbor share a 256-position
    // displacement group unless an entire strip covers that group.
    base += stripSlots*1024;
    if (stripWidth == 256 && active) jitter = table[base];
    device const uint *record = records+group*handoffWords*handoffPitch+tid;
    for (uint j = 0; j < handoffHead; ++j) {
        long2 out(0);
        if (active) {
            if (!(j & 7)) metadata = table[base+(2+j/8)*1024];
            long4 terms = loadHead(record, j, state);
            long4 pair = rollTerms(state, terms, u, args.factor, true);
            out = unitDigits(state, pair, int(j), false, jitter, metadata, false, edge);
        }
        unitStore(temp, digits, tid, start+stripWidth+j, out);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
}
