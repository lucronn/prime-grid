#pragma once

#include "gfn_discovery_ordinary_constants.h"
#include <cstdint>
#include <memory>
#include <stdexcept>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define ORDINARY_NTT_FN __host__ __device__ __forceinline__
#else
#define ORDINARY_NTT_FN inline
#endif

namespace ordinary_ntt {
namespace detail {
using U = unsigned;
using W = std::uint64_t;
static_assert(sizeof(U) == 4);

// Shoup multiplication of canonical residues. The quotient estimate is
// short by at most one, so the low word gives a remainder in [0,2q).
struct alignas(8) Factor {
    U value, reciprocal;

    static Factor make(U x, U q) {
        return {x, U((W(x) << 32)/q)};
    }

    ORDINARY_NTT_FN U times(U x, U q) const {
        const U estimate = U((W(x)*reciprocal) >> 32);
        const U r = x*value-estimate*q;
        return r >= q ? r-q : r;
    }
};

inline U power(W x, U exponent, U q) {
    W y = 1;
    while (exponent) {
        if (exponent & 1) y = y*x % q;
        x = x*x % q;
        exponent >>= 1;
    }
    return U(y);
}

template<U N>
struct Roots {
    static_assert(N >= 2 && (N & (N-1)) == 0);
    U q;
    Factor psi, inverse_even, inverse_odd;
    Factor cyclic[N];

    void prepare(U prime) {
        if (prime < 3 || prime >= (1u << 30) || (prime-1)%(2*N))
            throw std::invalid_argument("invalid ordinary NTT field");
        q = prime;
        U root = 0;
        for (U x = 2; x < q; ++x) {
            root = power(x, (q-1)/(2*N), q);
            if (power(root, N, q) == q-1) break;
        }
        if (power(root, N, q) != q-1)
            throw std::invalid_argument("missing ordinary NTT root");

        psi = Factor::make(root, q);
        const U scale = q-(q-1)/N;
        inverse_even = Factor::make(scale, q);
        inverse_odd = Factor::make(U(W(scale)*power(root, q-2, q)%q), q);
        // Store each cyclic stage contiguously. The last row contains all
        // even powers of psi needed to twist adjacent coefficient pairs.
        for (U half = 1; half < N; half *= 2) {
            const U step = power(root, N/half, q);
            U w = 1;
            for (U j = 0; j < half; ++j) {
                cyclic[half+j] = Factor::make(w, q);
                w = U(W(w)*step%q);
            }
        }
    }

    // The inverse of w^j is -w^(half-j) for w of order 2*half.
    ORDINARY_NTT_FN U inverse(U x, U half, U j) const {
        if (!j) return x;
        return cyclic[2*half-j].times(x ? q-x : 0, q);
    }

    template<bool Backward>
    ORDINARY_NTT_FN void twist(U* plane, U pair) const {
        U& even = plane[2*pair];
        U& odd = plane[2*pair+1];
        if constexpr (Backward) {
            even = inverse_even.times(inverse(even, N/2, pair), q);
            odd = inverse_odd.times(inverse(odd, N/2, pair), q);
        } else {
            const Factor w = cyclic[N/2+pair];
            even = w.times(even, q);
            odd = psi.times(w.times(odd, q), q);
        }
    }

    // Forward DIF produces bit-reversed values at all odd powers of psi.
    // Inverse DIT consumes them in place. Each pair has a single writer.
    template<bool Backward>
    ORDINARY_NTT_FN void butterfly(U* plane, U half, U pair) const {
        const U j = pair & (half-1);
        const U i = 2*pair-j;
        const U x = plane[i];
        U y = plane[i+half];
        if constexpr (Backward) y = inverse(y, half, j);
        const U sum = x+y;
        U difference = x >= y ? x-y : x+q-y;
        if constexpr (!Backward) difference = cyclic[half+j].times(difference, q);
        plane[i] = sum >= q ? sum-q : sum;
        plane[i+half] = difference;
    }

    ORDINARY_NTT_FN void square_value(U& x) const {
        x = U(W(x)*x%q);
    }
};

#undef ORDINARY_NTT_FN

#if defined(__CUDACC__) || defined(__CUDA__)
constexpr U size = ordinary_constants::length;
constexpr U fields = 12;
constexpr U threads = 256;
static_assert(sizeof(ordinary_constants::primes) == fields*sizeof(U));
using Table = Roots<size>;
inline Table* tables = nullptr;

inline void checked(cudaError_t error) {
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}

template<bool Backward>
__global__ void twist(U* data, const Table* roots) {
    const U pair = blockIdx.x*blockDim.x+threadIdx.x;
    if (pair < size/2)
        roots[blockIdx.y].twist<Backward>(data+blockIdx.y*size, pair);
}

template<bool Backward>
__global__ void stage(U* data, const Table* roots, U half) {
    const U pair = blockIdx.x*blockDim.x+threadIdx.x;
    if (pair < size/2)
        roots[blockIdx.y].butterfly<Backward>(data+blockIdx.y*size, half, pair);
}

static __global__ void pointwise(U* data, const Table* roots) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i < size) roots[blockIdx.y].square_value(data[blockIdx.y*size+i]);
}
#endif
} // namespace detail

#if defined(__CUDACC__) || defined(__CUDA__)
inline void init() {
    using namespace detail;
    if (tables) throw std::logic_error("ordinary NTT already initialized");
    auto plane = std::make_unique<Table>();
    Table* allocation = nullptr;
    checked(cudaMalloc(reinterpret_cast<void**>(&allocation), fields*sizeof(Table)));
    try {
        for (U j = 0; j < fields; ++j) {
            plane->prepare(ordinary_constants::primes[j]);
            checked(cudaMemcpy(allocation+j, plane.get(), sizeof(Table), cudaMemcpyHostToDevice));
        }
    } catch (...) {
        cudaFree(allocation);
        throw;
    }
    tables = allocation;
}

// Twelve canonical, unscaled, field-major planes. Multiplication by
// psi^i maps X^N+1 to a cyclic transform because psi^N = -1.
inline void square(unsigned* data) {
    using namespace detail;
    if (!data || !tables) throw std::invalid_argument("missing ordinary NTT buffer");
    const dim3 pairs((size/2+threads-1)/threads, fields);
    const dim3 entries((size+threads-1)/threads, fields);
    twist<false><<<pairs, threads>>>(data, tables);
    checked(cudaGetLastError());
    for (U half = size/2; half; half /= 2) {
        stage<false><<<pairs, threads>>>(data, tables, half);
        checked(cudaGetLastError());
    }
    pointwise<<<entries, threads>>>(data, tables);
    checked(cudaGetLastError());
    for (U half = 1; half < size; half *= 2) {
        stage<true><<<pairs, threads>>>(data, tables, half);
        checked(cudaGetLastError());
    }
    twist<true><<<pairs, threads>>>(data, tables);
    checked(cudaGetLastError());
}

inline void release() {
    if (detail::tables) {
        detail::checked(cudaFree(detail::tables));
        detail::tables = nullptr;
    }
}
#endif
} // namespace ordinary_ntt
