#pragma once

#include "mersenne_lane_field.cuh"

namespace lane_binary {

constexpr unsigned threads = 512;
constexpr unsigned tile = 8 * threads;
constexpr unsigned blocks = M / tile;
static_assert(L == 256 * 512 && M % tile == 0 && P == 524287);

// Keep signed butterfly intermediates in unsigned arithmetic modulo 2^32.
// A four-point output has magnitude below 4P (2P for nonzero frequencies).
// The two eighth-root multiplies increase that bound to 4P*512, so the
// largest final magnitude is below 2050P. Adding the bias before reduction
// gives an ordinary nonnegative integer strictly below 4100P < 2^32.
__device__ __forceinline__ unsigned finish(unsigned value) {
    value += 2050u * P;
    return reduce((value & P) + (value >> 19));
}

// w^(L/4) = i. Only the enclosing butterfly reduces the components.
__device__ __forceinline__ void four(Pair& a, Pair& b, Pair& c, Pair& d) {
    const Pair evenSum{a.a+c.a, a.b+c.b};
    const Pair evenDiff{a.a-c.a, a.b-c.b};
    const Pair oddSum{b.a+d.a, b.b+d.b};
    const Pair rotatedDiff{d.b-b.b, b.a-d.a};
    a = {evenSum.a+oddSum.a, evenSum.b+oddSum.b};
    b = {evenDiff.a+rotatedDiff.a, evenDiff.b+rotatedDiff.b};
    c = {evenSum.a-oddSum.a, evenSum.b-oddSum.b};
    d = {evenDiff.a-rotatedDiff.a, evenDiff.b-rotatedDiff.b};
}

template<bool RadixEight>
__device__ __forceinline__ void butterfly(Pair (&v)[8]) {
    four(v[0], v[2], v[4], v[6]);
    four(v[1], v[3], v[5], v[7]);
    if constexpr (RadixEight) {
        // w^(L/8) = -512(1+i), so no general field multiplies are needed.
        const Pair even[] = {v[0], v[2], v[4], v[6]};
        const Pair odd[] = {
            v[1],
            {(v[3].b-v[3].a) << 9, (0u-v[3].a-v[3].b) << 9},
            {0u-v[5].b, v[5].a},
            {(v[7].a+v[7].b) << 9, (v[7].b-v[7].a) << 9}
        };
        #pragma unroll
        for (unsigned i = 0; i < 4; ++i) {
            v[i] = {finish(even[i].a+odd[i].a), finish(even[i].b+odd[i].b)};
            v[i+4] = {finish(even[i].a-odd[i].a), finish(even[i].b-odd[i].b)};
        }
    } else {
        #pragma unroll
        for (unsigned i = 0; i < 8; ++i) v[i] = {finish(v[i].a), finish(v[i].b)};
    }
}

// Within a binary row, the carry surface groups the 128 width lanes
// of one logical line together. The row number remains j % 5.
__host__ __device__ constexpr unsigned carryOffset(unsigned j) {
    return (j % 1024)*128 + (j % L)/1024;
}

// A half warp accesses 16 aligned pairs. The swizzles preserve distinct
// pair banks when switching thread ownership at the two carry boundaries.
template<unsigned Columns, bool ReadCarry>
__device__ __forceinline__ unsigned initialExchange(unsigned row, unsigned column) {
    const unsigned position = row*Columns + column;
    if constexpr (ReadCarry) return position ^ ((row >> 2) & 15u);
    return position;
}

template<bool First, bool WriteCarry>
__device__ __forceinline__ unsigned exchange(unsigned row, unsigned column) {
    if constexpr (First) return (row*8 + column) ^ ((row >> 3) & 31u);
    if constexpr (WriteCarry) return (row*16 + column) ^ ((row >> 4) & 15u);
    return row*16 + column;
}

// j = a + 256*b, k = v + 512*u. First transform b -> v, multiply by
// w^(a*v), and store scratch[a*512+v]. Then transform a -> u. Both
// passes keep the three local FFT stages in registers and shared memory.
template<bool Inverse, bool Packed, bool First, bool Transposed = false>
__global__ __launch_bounds__(threads, 2)
void pass(Plane<Packed> input, Plane<Packed> output, const Pair* __restrict__ powers) {
    constexpr unsigned length = First ? 512 : 256;
    constexpr unsigned columns = tile / length;
    constexpr unsigned stride = L / length;
    constexpr unsigned span = length / 8;
    constexpr bool readCarry = Transposed && First && !Inverse;
    constexpr bool writeCarry = Transposed && !First && Inverse;
    const unsigned base = (blockIdx.x / (L / tile)) * L;
    const unsigned offset = (blockIdx.x % (L / tile)) * columns;
    const unsigned lane = threadIdx.x % columns;
    const unsigned index = threadIdx.x / columns;
    __shared__ Pair shared[tile];
    Pair values[8];

    unsigned inputLane = lane;
    unsigned inputIndex = index;
    if constexpr (readCarry) {
        inputLane = threadIdx.x / 64;
        inputIndex = 4*(threadIdx.x % 16) + (threadIdx.x / 16) % 4;
    }
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        const unsigned j = offset + inputLane + (inputIndex + span*r)*stride;
        values[r] = input.read(base + (readCarry ? carryOffset(j) : j));
        if constexpr (Inverse && First) values[r] = conj(values[r]);
    }
    butterfly<First>(values);  // 512 = 8*8*8, 256 = 4*8*8
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        shared[initialExchange<columns, readCarry>(inputIndex + span*r, inputLane)] = values[r];
    }
    __syncthreads();

    // After the first radix, each low frequency owns 64 time indices.
    const unsigned low = index / 8;
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        const unsigned row = 64*low + index%8 + 8*r;
        values[r] = shared[initialExchange<columns, readCarry>(row, lane)];
        if (r) values[r] = mul(values[r], powers[low*r*(L / span)]);
    }
    butterfly<true>(values);
    __syncthreads();
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        shared[exchange<First, writeCarry>(index + span*r, lane)] = values[r];
    }
    __syncthreads();

    unsigned frequency = First ? threadIdx.x % span : index;
    unsigned column = First ? threadIdx.x / span : lane;
    if constexpr (writeCarry) {
        frequency = 2*(threadIdx.x % 16) + (threadIdx.x / 16) % 2;
        column = threadIdx.x / 32;
    }
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        values[r] = shared[exchange<First, writeCarry>(8*frequency + r, column)];
        if (r) values[r] = mul(values[r], powers[frequency*r*stride]);
    }
    butterfly<true>(values);
    #pragma unroll
    for (unsigned r = 0; r < 8; ++r) {
        const unsigned k = frequency + span*r;
        const unsigned x = offset + column;
        if constexpr (First) {
            output.write(base + x*512 + k, mul(values[r], powers[x*k]));
        } else {
            Pair z = values[r];
            if constexpr (Inverse) {
                // IFFT(z) = conj(FFT(conj(z))) / L, and L^-1 = 4 mod P.
                z = conj(z);
                z = {((z.a << 2) & P) | (z.a >> 17), ((z.b << 2) & P) | (z.b >> 17)};
            }
            const unsigned j = k*512 + x;
            output.write(base + (writeCarry ? carryOffset(j) : j), z);
        }
    }
}

}  // namespace lane_binary

// Transposed changes only the forward input and normalized inverse output.
// The intermediate scratch and both spectral interfaces use natural order.
template<bool Inverse, bool Packed, bool Transposed = false>
void binary(Plane<Packed> input, Plane<Packed> scratch, Plane<Packed> output, const Pair* powers) {
    lane_binary::pass<Inverse, Packed, true, Transposed><<<lane_binary::blocks, lane_binary::threads>>>(
        input, scratch, powers);
    lane_binary::pass<Inverse, Packed, false, Transposed><<<lane_binary::blocks, lane_binary::threads>>>(
        scratch, output, powers);
}
