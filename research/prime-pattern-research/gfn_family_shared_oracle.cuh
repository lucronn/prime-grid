// Device validation protocol: check every packed field header, shuffled
// power and reciprocal before uploading roots. Reject damaged tables.
// Run each square mode and both destination aliases of the product against
// the ordinary transform and two-pass carry. The caller synchronizes and
// checks every output word before trusting a device timing.
#pragma once
#include "gfn_family_shared_backend.cuh"
#include "gfn_discovery_ordinary_ntt.cuh"

namespace shared_oracle {
namespace ref = ordinary_ntt::detail;
namespace plan = ordinary_constants;
using ref::U;
using ref::W;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif

inline void check_roots(const std::vector<uint2>& roots) {
    constexpr U length = plan::length/2;
    static_assert(length == 1u<<20 && dither_transform::length == length);
    if (roots.size() != 12*length) throw std::invalid_argument("wrong root count");
    std::vector<U> powers(length);
    for (U field = 0; field < 12; ++field) {
        const U q = plan::primes[field];
        const auto* plane = roots.data()+field*length;
        if (plane[0].x != q || plane[0].y != 0)
            throw std::runtime_error("wrong packed field header");

        // The first quadratic nonresidue generates the ordinary twist.
        // Its square gives a primitive N-th root. Walk the powers in
        // ascending exponent order, independently of the packed tree.
        U base = 2;
        while (base < q && ref::power(base,(q-1)/2,q) != q-1) ++base;
        if (base == q) throw std::runtime_error("missing field generator");
        const U psi = ref::power(base,(q-1)/(2*plan::length),q);
        const W omega = W(psi)*psi%q;
        powers[0] = 1;
        for (U i = 1; i < length; ++i) powers[i] = U(powers[i-1]*omega%q);
        if (powers.back()*omega%q != q-1) throw std::runtime_error("wrong root order");

        // Nine outer levels keep their order. Each subsequent four-level
        // subtree stores the lane inside the group instead of outside.
        for (U level = 0; level < 20; ++level) {
            const U span = 1u<<level;
            const U groupBits = level < 9 ? 0 : (level-9)%4;
            const U lanes = span>>groupBits;
            for (U i = 0; i < span; ++i) {
                const U logical = span + ((i%lanes)<<groupBits) + i/lanes;
                U exponent = 0;
                for (U b = 0; b < 20; ++b) exponent = 2*exponent+((logical>>b)&1);
                const auto word = plane[span+i];
                const W scaled = W(powers[exponent])<<32;
                if (word.x != powers[exponent] || W(word.y)*q > scaled ||
                    (W(word.y)+1)*q <= scaled)
                    throw std::runtime_error("invalid packed power or reciprocal");
            }
        }
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
static __global__ void point_product(U* left, const U* right, const ref::Table* roots) {
    const U index = blockIdx.y*ref::size + blockIdx.x*blockDim.x + threadIdx.x;
    left[index] = U(W(left[index])*right[index]%roots[blockIdx.y].q);
}

// Each instance owns the ordinary tables, independent of other engines.
struct Reference {
private:
    static_assert(ref::size == 1u<<21 && ref::threads == 256 && ref::fields == 12);
    static constexpr std::size_t bytes = ref::size*ref::fields*sizeof(U);
    ref::Table* tables = nullptr;
    U* right = nullptr;
    ordinary_carry::I* scratch = nullptr;

    static bool partial(const U* a, const U* b) {
        const auto x = reinterpret_cast<std::uintptr_t>(a);
        const auto y = reinterpret_cast<std::uintptr_t>(b);
        return x != y && (x < y ? y-x : x-y) < bytes;
    }

    cudaError_t release() noexcept {
        cudaError_t status = cudaSuccess;
        auto dispose = [&](auto*& p) {
            if (!p) return;
            const auto result = cudaFree(p);
            p = nullptr;
            if (status == cudaSuccess) status = result;
        };
        dispose(scratch);
        dispose(right);
        dispose(tables);
        return status;
    }

    void forward(U* data) const {
        const dim3 pairs(ref::size/(2*ref::threads), ref::fields);
        ref::twist<false><<<pairs,ref::threads>>>(data,tables);
        ref::checked(cudaGetLastError());
        for (U half = ref::size/2; half; half /= 2) {
            ref::stage<false><<<pairs,ref::threads>>>(data,tables,half);
            ref::checked(cudaGetLastError());
        }
    }

    void inverse(U* data) const {
        const dim3 pairs(ref::size/(2*ref::threads), ref::fields);
        for (U half = 1; half < ref::size; half *= 2) {
            ref::stage<true><<<pairs,ref::threads>>>(data,tables,half);
            ref::checked(cudaGetLastError());
        }
        ref::twist<true><<<pairs,ref::threads>>>(data,tables);
        ref::checked(cudaGetLastError());
    }

public:
    Reference() {
        try {
            ref::checked(cudaMalloc(reinterpret_cast<void**>(&tables),ref::fields*sizeof(ref::Table)));
            ref::checked(cudaMalloc(reinterpret_cast<void**>(&right),bytes));
            const auto count = ordinary_carry::stride*ref::size;
            ref::checked(cudaMalloc(reinterpret_cast<void**>(&scratch),count*sizeof(*scratch)));
            auto plane = std::make_unique<ref::Table>();
            for (U j = 0; j < ref::fields; ++j) {
                plane->prepare(plan::primes[j]);
                ref::checked(cudaMemcpy(tables+j,plane.get(),sizeof(*tables),cudaMemcpyHostToDevice));
            }
        } catch (...) {
            release();
            throw;
        }
    }
    Reference(const Reference&) = delete;
    Reference& operator=(const Reference&) = delete;
    ~Reference() { release(); }
    void close() { ref::checked(release()); }

    void calculate(U* dst, const U* a, const U* b, U factor) {
        if (!tables) throw std::logic_error("reference already closed");
        if (!dst || !a || !b || (factor != 1 && (factor != 3 || a != b)) ||
            partial(dst,a) || partial(dst,b) || partial(a,b))
            throw std::invalid_argument("invalid reference operation");
        // Save b before writing dst, even when the destination aliases b.
        if (a != b) ref::checked(cudaMemcpy(right,b,bytes,cudaMemcpyDeviceToDevice));
        if (dst != a) ref::checked(cudaMemcpy(dst,a,bytes,cudaMemcpyDeviceToDevice));
        forward(dst);
        const dim3 grid(ref::size/ref::threads,ref::fields);
        if (a == b) {
            ref::pointwise<<<grid,ref::threads>>>(dst,tables);
        } else {
            forward(right);
            point_product<<<grid,ref::threads>>>(dst,right,tables);
        }
        ref::checked(cudaGetLastError());
        inverse(dst);
        ordinary_carry::decompose<<<ref::size/256,256>>>(dst,scratch,factor);
        ref::checked(cudaGetLastError());
        ordinary_carry::assemble<<<ref::size/256,256>>>(scratch,dst);
        ref::checked(cudaGetLastError());
    }
};
#endif
} // namespace shared_oracle
