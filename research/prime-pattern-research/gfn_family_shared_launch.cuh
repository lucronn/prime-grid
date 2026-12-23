// One attempt of the four-span weighted scan. All declared buffers refer
// to the current device and remain exclusively owned through comparison.
#pragma once
#include "gfn_family_shared_backend.cuh"
#include "gfn_family_shared_rows.h"

namespace shared_launch {
using shared_wide::U;
using shared_wide::checked;
namespace rows = shared_rows;
namespace ntt = shared_wide::ntt;
constexpr int left = rows::slots, right = left+1, roots = right+1, count = roots+1;
constexpr size_t bytes = ntt::words*sizeof(U);
static_assert(bytes == 96u<<20 && bytes == ntt::fields*ntt::length*sizeof(uint2));

struct Slice {
    void* address;
    size_t size;
};

// The callback receives two DEVICE pointers. It must verify the complete
// images, distinguish malformed residues from unequal values and throw on
// transfer errors. A true result still requires the separate local checks.
using Compare = bool (*)(const U*, const U*);

namespace detail {
class Engine {
    std::array<void*,count> buffers{};
    std::array<bool,rows::slots> ready{};
    Compare compare;

    const U* read(int slot) const {
        if (slot < 0 || slot >= rows::slots || !ready[slot])
            throw std::invalid_argument("invalid shared image read");
        return static_cast<const U*>(buffers[slot]);
    }

    U* write(int slot) const {
        if (slot < rows::joint || slot >= rows::slots)
            throw std::invalid_argument("protected shared image");
        return static_cast<U*>(buffers[slot]);
    }

    void product(int dst, int a, int b, U factor) {
        shared_wide::calculate(write(dst),read(a),read(b),factor,
                               static_cast<U*>(buffers[left]),static_cast<U*>(buffers[right]),
                               static_cast<const uint2*>(buffers[roots]));
        ready[dst] = true;
    }

public:
    Engine(const Slice* slices, size_t length, Compare equal) : compare(equal) {
        if (!slices || length != count || !compare)
            throw std::invalid_argument("missing shared buffers or comparator");
        std::array<uintptr_t,rows::slots> images;
        for (int i = 0; i < count; ++i) {
            const auto start = reinterpret_cast<uintptr_t>(slices[i].address);
            const size_t alignment = i == roots ? sizeof(uint2) : alignof(U);
            if (!start || start%alignment || slices[i].size != bytes ||
                start > UINTPTR_MAX-(bytes-1))
                throw std::invalid_argument("invalid shared buffer extent");
            if (i < rows::slots) {
                images[i] = start;
            } else {
                for (int j = 0; j < i; ++j) {
                    const auto other = reinterpret_cast<uintptr_t>(buffers[j]);
                    if (std::max(start,other)-std::min(start,other) < bytes)
                        throw std::invalid_argument("overlapping workspace or roots");
                }
            }
            buffers[i] = slices[i].address;
        }
        rows::disjoint(images,bytes);
        std::fill_n(ready.begin(),rows::joint,true);
    }

    void square(int dst, bool triple) { product(dst,dst,dst,triple ? 3u : 1u); }
    void multiply(int dst, int a, int b) { product(dst,a,b,1); }

    void copy(int dst, int src) {
        if (dst == src) throw std::invalid_argument("aliased shared copy");
        checked(cudaMemcpy(write(dst),read(src),bytes,cudaMemcpyDeviceToDevice));
        ready[dst] = true;
    }

    void three(int dst) {
        U* output = write(dst);
        checked(cudaMemset(output,0,bytes));
        const U value = 3;
        for (int field = 0; field < ntt::fields; ++field)
            checked(cudaMemcpy(output+field*ntt::size,&value,sizeof(value),cudaMemcpyHostToDevice));
        ready[dst] = true;
    }

    bool same(int a, int b) const {
        if (a != rows::result || b != rows::end4)
            throw std::invalid_argument("invalid final comparison");
        const U* actual = read(a);
        const U* expected = read(b);
        checked(cudaDeviceSynchronize());
        return compare(actual,expected);
    }
};
} // namespace detail

// Discard the engine and all scratch readiness on any error. The caller
// must re-establish a healthy context and trusted inputs before retrying.
inline bool submit(const Slice* slices, size_t length, const std::array<rows::Word,4>& terms,
                   Compare equal) {
    detail::Engine engine(slices,length,equal);
    return rows::compare(engine,terms);
}
} // namespace shared_launch
