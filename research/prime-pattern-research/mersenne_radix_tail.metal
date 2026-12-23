#include <metal_stdlib>
using namespace metal;

#if FIELD_BITS == 61
using FieldPair = ulong2;
constant ulong scaleBase = 1ul << 61;
#else
using FieldPair = uint2;
constant uint scaleBase = 1u << 31;

// All components are canonical residues modulo p = 2^31 - 1.
constant uint field31 = 0x7fffffffu;

inline uint2 reducep(uint2 x) {
    return min(x, x - field31);
}

inline uint2 addp(uint2 x, uint2 y) {
    return reducep(x + y);
}

inline uint2 subp(uint2 x, uint2 y) {
    uint2 d = x - y;
    return min(d, d + field31);
}

inline uint2 conjp(uint2 x) {
    return uint2(x.x, min(field31 - x.y, 0u - x.y));
}

inline uint2 scalep(uint2 x, uint y) {
    uint2 lo = x*y;
    uint2 hi = mulhi(x, uint2(y));
    return reducep((lo & field31) + ((hi << 1) | (lo >> 31)));
}

inline uint2 mulp(uint2 x, uint2 y) {
    return addp(scalep(x, y.x), scalep(conjp(x).yx, y.y));
}

inline uint2 betap(uint2 x) {
    // b+ = -1/2 + 2094509257 i.
    uint2 halves = (x >> 1) | ((x & 1u) << 30);
    return subp(scalep(conjp(x).yx, 2094509257u), halves);
}

inline uint2 four_times(uint2 x) {
    return ((x << 2) & field31) | (x >> 29);
}

#endif

inline uint reversed(uint index, uint size) {
    return reverse_bits(index) >> clz(size - 1u);
}

// Each thread owns one butterfly in each line. Forward DIT consumes
// bit-reversed input. Inverse DIF returns bit-reversed output.
template<uint Size, uint Lines, bool Inverse>
inline void binary_transform(threadgroup FieldPair *values, device const FieldPair *roots, uint tid) {
    for (uint step = 1; step < Size; step *= 2) {
        uint span = Inverse ? Size / (2*step) : step;
        uint j = tid & (span-1);
        uint address = 2*tid - j;
        FieldPair phase = roots[j*(L/2)/span];
        if (Inverse) phase = conjp(phase);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint row = 0; row < Lines; ++row) {
            uint base = address + row*Size;
            FieldPair x = values[base], y = values[base + span];
            if (!Inverse) y = mulp(y, phase);
            values[base] = addp(x, y);
            values[base + span] = Inverse ? mulp(subp(x, y), phase) : subp(x, y);
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

kernel void width_in(device const FieldPair *input [[buffer(0)]],
                     device FieldPair *output [[buffer(1)]],
                     device const FieldPair *roots [[buffer(2)]],
                     uint group [[threadgroup_position_in_grid]],
                     uint tid [[thread_index_in_threadgroup]]) {
    threadgroup FieldPair values[W];
    for (uint j = tid; j < W; j += W/2)
        values[reversed(j, W)] = input[group*W + j];
    binary_transform<W, 1, false>(values, roots, tid);
    for (uint j = tid; j < W; j += W/2)
        output[group*W + j] = values[j];
}

kernel void width_out(device const FieldPair *input [[buffer(0)]],
                      device FieldPair *output [[buffer(1)]],
                      device const FieldPair *roots [[buffer(2)]],
                      uint group [[threadgroup_position_in_grid]],
                      uint tid [[thread_index_in_threadgroup]]) {
    threadgroup FieldPair values[W];
    // DIF starts in natural order, in contrast to the forward DIT.
    for (uint j = tid; j < W; j += W/2)
        values[j] = input[group*W + j];
    binary_transform<W, 1, true>(values, roots, tid);
    for (uint j = tid; j < W; j += W/2)
        output[group*W + j] = scalep(values[reversed(j, W)], scaleBase/W);
}

inline uint partner_index(uint u, uint v) {
    return (0u - v - uint(u != 0)) & (H-1);
}

template<uint Lines>
inline void finish_tail(threadgroup FieldPair *values, device FieldPair *output,
                        device const FieldPair *roots, thread const uint *offsets,
                        uint tid, uint writes) {
    binary_transform<H, Lines, true>(values, roots, tid);
    for (uint row = 0; row < writes; ++row) {
        for (uint j = tid; j < H; j += H/2) {
            FieldPair x = values[row*H + reversed(j, H)];
            output[offsets[row] + j] = scalep(x, scaleBase/(4*H));
        }
    }
}

// Powers of g^((p-1)/RADIX). For radix nine g = 3 would have order three
// after exponentiation, so use g = 5 for a primitive ninth root.
#if RADIX == 9 && FIELD_BITS == 31
constant uint odd_roots[RADIX] = {
    1u, 765383222u, 864490562u, 1513477735u, 1072993205u,
    809695498u, 634005911u, 309107220u, 473297587u
};
#elif RADIX == 11 && FIELD_BITS == 31
constant uint odd_roots[RADIX] = {
    1u, 298192073u, 2080850853u, 280409897u, 353622995u, 100973744u,
    327571245u, 219454379u, 2139961118u, 1969212174u, 819686109u
};
#endif

kernel void scalar_tail(device const FieldPair *input [[buffer(0)]],
                        device FieldPair *output [[buffer(1)]],
                        device const FieldPair *roots [[buffer(2)]],
                        uint group [[threadgroup_position_in_grid]],
                        uint tid [[thread_index_in_threadgroup]]) {
    threadgroup FieldPair values[2*H];
    uint row = group / (B/2+1);
    uint u = group % (B/2+1);
    uint reflected = (0u-u) & (B-1);
    uint offsets[2] = {row*L + u*H, row*L + reflected*H};
    // A duplicated local line handles the two self-paired lines without
    // concurrent writes. Only the first copy is committed in that case.
    for (uint r = 0; r < 2; ++r)
        for (uint j = tid; j < H; j += H/2)
            values[r*H + reversed(j, H)] = input[offsets[r] + j];
    binary_transform<H, 2, false>(values, roots, tid);
    for (uint v = tid; v < H; v += H/2) {
        uint other = H + partner_index(u, v);
        FieldPair x = values[v], y = conjp(values[other]);
        FieldPair d = subp(x, y);
        FieldPair phase = roots[u + B*v];
#if RADIX == 9 || RADIX == 11 || FIELD_BITS == 61
        phase = scalep(phase, odd_roots[row]);
#endif
        FieldPair correction = mulp(addp(FieldPair(1, 0), phase), mulp(d, d));
        values[v] = subp(four_times(mulp(x, x)), correction);
        values[other] = conjp(subp(four_times(mulp(y, y)), correction));
    }
    finish_tail<2>(values, output, roots, offsets, tid, u == reflected ? 1 : 2);
}

#if RADIX == 5 && FIELD_BITS == 31
struct Remainder {
    uint2 a, c;
};

inline Remainder square_remainder(Remainder x, uint2 linear) {
    return {mulp(subp(x.a, x.c), addp(x.a, x.c)), mulp(x.c, linear)};
}

kernel void quadratic_tail(device const uint2 *input [[buffer(0)]],
                           device uint2 *output [[buffer(1)]],
                           device const uint2 *roots [[buffer(2)]],
                           uint u [[threadgroup_position_in_grid]],
                           uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint2 values[4*H];
    uint reflected = (0u-u) & (B-1);
    uint offsets[4] = {L + u*H, 2*L + u*H, 3*L + reflected*H, 4*L + reflected*H};
    for (uint r = 0; r < 4; ++r)
        for (uint j = tid; j < H; j += H/2)
            values[r*H + reversed(j, H)] = input[offsets[r] + j];
    binary_transform<H, 4, false>(values, roots, tid);
    for (uint v = tid; v < H; v += H/2) {
        uint other = 2*H + partner_index(u, v);
        Remainder x{values[v], values[H + v]};
        Remainder y{conjp(values[other]), conjp(values[H + other])};
        Remainder d{subp(x.a, y.a), subp(x.c, y.c)};
        uint2 lx = addp(addp(x.a, x.a), betap(x.c));
        uint2 ly = addp(addp(y.a, y.a), betap(y.c));
        Remainder xx = square_remainder(x, lx);
        Remainder yy = square_remainder(y, ly);
        Remainder dd = square_remainder(d, subp(lx, ly));
        // Subtract (1 + omega^k z) (x-y)^2 from both scaled squares.
        uint2 phase = roots[u + B*v];
        uint2 a = subp(dd.a, mulp(phase, dd.c));
        uint2 c = addp(dd.c, mulp(phase, addp(dd.a, betap(dd.c))));
        values[v] = subp(four_times(xx.a), a);
        values[H + v] = subp(four_times(xx.c), c);
        values[other] = conjp(subp(four_times(yy.a), a));
        values[H + other] = conjp(subp(four_times(yy.c), c));
    }
    finish_tail<4>(values, output, roots, offsets, tid, 4);
}
#endif
