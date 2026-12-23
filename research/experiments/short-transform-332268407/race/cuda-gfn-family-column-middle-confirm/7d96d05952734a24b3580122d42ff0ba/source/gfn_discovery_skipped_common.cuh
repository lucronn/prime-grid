#include "gfn_discovery_match_prepare.cuh"
#include "gfn_discovery_ordinary_check.cuh"
#include "gfn_discovery_continuous_boundary.cuh"

#include <chrono>
#include <memory>

namespace {
using publication::elapsed;
constexpr int rounds = 8;
constexpr int warm = 28;
constexpr int mixed = 1584;
constexpr int plain = 1537;
constexpr int counts[] = {mixed, plain};
constexpr int wraps[] = {0, 1, 0, 1, 1, 0, 1, 0};
static_assert(mixed == 48*33 && plain == 47*32+33);
static_assert(sizeof(exponent_bits) >= warm+mixed+2);
static_assert(boundary::plans[0].d == 484 && ref::multiplier == 484);

struct Snapshot {
    U* image = allocate<U>(words);
    uint8_t* bits = allocate<uint8_t>(length);

    void save(const U* input, const uint8_t* parity) {
        check(cudaMemcpy(image,input,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(bits,parity,length,cudaMemcpyDeviceToDevice));
    }

    bool identical(const U* input, const uint8_t* parity) const {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare<<<words/256,256>>>(image,input,input,bits,parity,parity,alarm);
        check(cudaGetLastError());
        U mismatch = ~0u;
        check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        require(mismatch==0 || mismatch==3,"invalid parity or comparison flag");
        return mismatch==0;
    }

    ~Snapshot() {
        cudaFree(image);
        cudaFree(bits);
    }
};

} // namespace

namespace cadence {
double clock_ms() {
    const auto now = std::chrono::steady_clock::now();
    static const auto origin = now;
    return std::chrono::duration<double,std::milli>(now-origin).count();
}

} // namespace cadence
