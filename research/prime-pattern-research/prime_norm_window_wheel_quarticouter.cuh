#pragma once

// Include after prime_norm_window_wheel_quarticdevicefft.cuh.
namespace qgpu {

template<bool inverse, U P>
__device__ __forceinline__ Pair bridge_product(Pair z, unsigned index, const Pair* middle) {
    if constexpr (inverse) return mul<P>(z,conj<P>(middle[index]));
    else return mul<P>(z,middle[index]);
}

// Each block owns two consecutive rows of a plane. The source and destination
// are distinct. middle[x*side + u] = omega^(x*u) is symmetric, so both
// directions read it in contiguous row order.
template<bool inverse, U modulus, class Table = Pair, class Bridge = Pair, bool single = false, bool fold = false>
__global__ __launch_bounds__(128, 4)
void outer_kernel(const Pair* __restrict__ input, Pair* __restrict__ output,
                  const Table* __restrict__ small, const Bridge* __restrict__ middle) {
    constexpr auto P = arithmetic_modulus<modulus,single>();
    static_assert(side == 512 && length == side*side && sizeof(Pair) == 16);
    __shared__ Pair tile[2][side];
    const unsigned lane = threadIdx.x;
    const unsigned row = threadIdx.y;
    const unsigned first = 2*blockIdx.x;
    const unsigned plane = length*blockIdx.y;
    const unsigned natural = (first+row)*side + lane;

    // On the transposed side two adjacent lanes visit the same column and
    // opposite rows. The first row is even, filling an aligned 32-byte sector.
    const unsigned sourceRow = lane & 1u;
    const unsigned column = 32*row + (lane >> 1);
    const unsigned transposed = column*side + first + sourceRow;

    // XOR the row into bit 2 of the shared column. Every group of eight
    // lanes now touches all eight 16-byte bank groups in either ordering.
    const unsigned rowSlot = lane ^ (row << 2);
    const unsigned transposedSlot = column ^ (sourceRow << 2);
    // Explicit components keep the bridge copies vectorized in LLVM PTX.
    Pair v[8];
    if constexpr (inverse) {
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) {
            const Pair z = input[plane+transposed+64*side*j];
            tile[sourceRow][transposedSlot+64*j] = {z.x, z.y};
        }
        __syncthreads();
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j)
            v[j] = bridge_product<true,P>(tile[row][rowSlot+64*j],natural+64*j,middle);
        __syncthreads(); // Finish the transpose before the FFT reuses the tile.
    } else {
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j)
            v[j] = input[plane+natural+64*j];
    }

    fft512<inverse, P, fold>(v, tile[row], small);

    if constexpr (inverse) {
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j)
            output[plane+natural+64*j] = v[j];
    } else {
        __syncthreads(); // Finish all FFT reads before overwriting the tile.
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j)
            tile[row][rowSlot+64*j] = bridge_product<false,P>(v[j],natural+64*j,middle);
        __syncthreads();
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) {
            const Pair z = tile[sourceRow][transposedSlot+64*j];
            output[plane+transposed+64*side*j] = {z.x, z.y};
        }
    }
}

template<bool inverse, U P, bool single = false, bool fold = false, class Table, class Bridge>
inline void outer(const Pair* input, Pair* output, const Table* small, const Bridge* middle) {
    outer_kernel<inverse,P,Table,Bridge,single,fold>
        <<<dim3(side/2, planes), dim3(64, 2)>>>(input, output, small, middle);
}

} // namespace qgpu
