// Physical compact export and ordinary equality on the two public radices.
#include <cuda_runtime.h>
#include "gfn_family_link.cuh"
#include "gfn_family_shared_compare.h"

#if !defined(__CUDA_ARCH__)
#include <chrono>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <vector>

namespace {
namespace plan = ordinary_constants;
using U = unsigned;
using Image = std::vector<U>;
using Bits = std::vector<std::uint8_t>;
using Big = mpz_class;
using Clock = std::chrono::steady_clock;
constexpr int n = plan::length, d = plan::multiplier;
constexpr int words = 12*n, calls = 8;
constexpr size_t bytes = words*sizeof(U);
static_assert(n == 1<<21 && d == WIDE_PLAN && (d == 484 || d == 538));
const Big base(plan::radix);
const Big unit = base/d;
const Big limit = 3*base/2;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
#include "gfn_warp_sensor.cuh"

template<class F>
void profile(const char* name, F kernel) {
    cudaFuncAttributes a{};
    int active = 0;
    check(cudaFuncGetAttributes(&a, kernel));
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active, kernel, 256, 0));
    require(a.binaryVersion == 75 && a.maxThreadsPerBlock >= 256 &&
            a.sharedSizeBytes == 1024 && active > 0, "kernel capacity");
    std::printf("RESOURCE %s 256 %d %zu %zu %d\n", name, a.numRegs,
                a.sharedSizeBytes, a.localSizeBytes, active);
}

void device() {
    int ordinal = -1;
    cudaDeviceProp prop{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&prop, ordinal));
    require(std::strcmp(prop.name, "Tesla T4") == 0 && prop.major == 7 &&
            prop.minor == 5 && prop.multiProcessorCount == 40, "unexpected device");
    std::printf("DEVICE %d %s %d.%d %d\n", d, prop.name, prop.major, prop.minor,
                prop.multiProcessorCount);
    profile("convert", family_link::convert_kernel);
    profile("compare", family_link::compare_kernel);
}

template<class T>
void upload(T* target, const std::vector<T>& host) {
    check(cudaMemcpy(target, host.data(), host.size()*sizeof(T), cudaMemcpyHostToDevice));
}

template<class T>
void verify(const T* src, const std::vector<T>& expected) {
    std::vector<T> actual(expected.size());
    check(cudaMemcpy(actual.data(), src, actual.size()*sizeof(T), cudaMemcpyDeviceToHost));
    require(actual == expected, "altered input or incorrect output");
}

// Keep every timed export until its entire image has been checked.
struct Arena {
    U *compact, *converted, *equal, *unequal, *zero, *batch;
    std::uint8_t* bits;

    void prepare() {
        void* address = nullptr;
        check(cudaMalloc(&address, (5+calls)*bytes));
        compact = static_cast<U*>(address);
        converted = compact+words;
        equal = converted+words;
        unequal = equal+words;
        zero = unequal+words;
        batch = zero+words;
        check(cudaMalloc(&address, n));
        bits = static_cast<std::uint8_t*>(address);
    }
    void close() {
        check(cudaFree(bits));
        check(cudaFree(compact));
    }
};

void ordinary(Image& image, int i, const Big& x) {
    for (int j = 0; j < 12; ++j)
        image[j*n+i] = mpz_fdiv_ui(x.get_mpz_t(), plan::primes[j]);
}

void compact(Image& image, Bits& bits, int i, const Big& x) {
    bits[i] = mpz_odd_p(x.get_mpz_t());
    for (int j = 0; j < 11; ++j) {
        const U q = plan::fields[j];
        const auto scaled = mpz_fdiv_ui(x.get_mpz_t(), q)*plan::scales[j];
        U raw = scaled % q;
        if (raw && ((j+i)&1)) raw -= q;
        image[j*n+i] = raw;
    }
}

template<class F>
void reject(const char* reason, F attempt) {
    bool caught = false;
    try {
        attempt();
    } catch (const std::runtime_error& error) {
        if (std::strcmp(error.what(), reason) != 0) throw;
        caught = true;
    }
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());
    require(caught, "accepted malformed image");
}

void controls(const Arena& a) {
    Image small(11*n), left(words), right(words);
    Bits bits(n);
    auto convert = [&] {
        upload(a.compact, small);
        upload(a.bits, bits);
        family_link::convert(a.converted, a.compact, a.bits);
    };
    // d*(+/- S)*C^(n-1) is -/+ 1. The prior sign is a stale endpoint.
    convert();
    require(family_link::same(a.converted, nullptr), "zero export");
    for (int sign : {1, -1}) {
        compact(small, bits, n-1, sign*unit);
        convert();
        ordinary(right, 0, -sign);
        upload(a.equal, right);
        require(family_link::same(a.converted, a.equal) &&
                !family_link::same(a.converted, nullptr), "signed unit wrap");
        ordinary(right, 0, sign);
        upload(a.equal, right);
        require(!family_link::same(a.converted, a.equal), "stale unit accepted");
        // The difference is exactly 3*sign*(C^n+1).
        ordinary(left, 0, 3*sign);
        ordinary(left, n-1, sign*limit);
        ordinary(right, 0, 0);
        ordinary(right, n-1, -sign*limit);
        upload(a.equal, left);
        upload(a.unequal, right);
        require(family_link::same(a.equal, a.unequal), "magnitude-three carry");
        ordinary(right, n-1, 0);
    }
    compact(small, bits, n-1, 0);
    for (int value : {1, 2, 255}) {
        bits.back() = value;
        reject("invalid compact image", convert);
    }
    bits.back() = 0;
    for (U raw : {1u, plan::fields[10], 0u-plan::fields[10]}) {
        small.back() = raw;
        reject("invalid compact image", convert);
    }
    // The first digit already differs. A bad last word must still throw.
    ordinary(left, 0, 1);
    upload(a.zero, right);
    auto malformed = [&] {
        upload(a.unequal, left);
        reject("invalid ordinary image", [&] { family_link::same(a.unequal, a.zero); });
        reject("invalid ordinary image", [&] { family_link::same(a.zero, a.unequal); });
        reject("invalid ordinary image", [&] { family_link::same(a.unequal, nullptr); });
    };
    ordinary(left, n-1, 0);
    for (U raw : {1u, plan::primes[11]}) {
        left.back() = raw;
        malformed();
    }
    for (int sign : {-1, 1}) {
        compact(small, bits, n-1, sign*(base+1));
        reject("invalid compact image", convert);
        ordinary(left, n-1, sign*(limit+1));
        malformed();
    }
    compact(small, bits, n-1, 0);
    convert();
    require(family_link::same(a.converted, nullptr), "failure status persisted");
}

struct Dense {
    Image small = Image(11*n), actual = Image(words), equal = Image(words);
    Image unequal = Image(words), zero = Image(words);
    Bits bits = Bits(n);

    void prepare(const Arena& a) {
        require(unit*d == base, "incorrect radix");
        gmp_randclass rng(gmp_randinit_mt);
        rng.seed(20261223UL);
        const Big third = unit/3;
        // x_i = S*c_i+r_i. An independent ordinary representative has digits
        // d*r_i+c_(i-1). Add a dense zero C*h_i-h_(i-1) to vary every carry.
        // The two predecessor seeds are the negatives of the final carries.
        int previous = -d, prior = 1;
        for (int i = 0; i < n; ++i) {
            const int h = (i&1) ? -1 : 1;
            int c = (131*i + 17) % (2*d-1) - (d-1);
            Big r = rng.get_z_range(2*third+1)-third;
            if (i == 0 || i == n-1) {
                c = i == 0 ? -d : d;
                r = 0;
            }
            compact(small, bits, i, unit*c+r);
            const Big z = base*h-prior;
            ordinary(zero, i, z);
            ordinary(equal, i, z+d*r+previous);
            previous = c;
            prior = h;
        }
        require(previous == d && prior == -1, "incorrect wrap seed");
        upload(a.compact, small);
        upload(a.bits, bits);
        upload(a.equal, equal);
        upload(a.zero, zero);
        family_link::convert(a.converted, a.compact, a.bits);
        check(cudaMemcpy(actual.data(), a.converted, bytes, cudaMemcpyDeviceToHost));
        ordinary_compare::check(small.data(), bits.data(), actual.data());
        require(actual != equal && shared_equality::same(actual.data(), equal.data(), n),
                "GMP equal control");
        // Test the last digit alone, then make every digit differ for timing.
        // A mismatch at one site would underexercise the sticky status update.
        unequal = equal;
        for (int j = 0; j < 12; ++j) {
            U& last = unequal[(j+1)*n-1];
            last = (last+1) % plan::primes[j];
        }
        upload(a.unequal, unequal);
        require(!family_link::same(a.converted, a.unequal), "stale final digit");
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < n-1; ++i)
                unequal[j*n+i] = (equal[j*n+i]+1) % plan::primes[j];
        upload(a.unequal, unequal);
        require(!shared_equality::same(actual.data(), unequal.data(), n), "GMP stale control");
        const Image blank(words);
        require(shared_equality::same(zero.data(), blank.data(), n), "GMP zero control");
        require(family_link::same(a.converted, a.equal) &&
                !family_link::same(a.converted, a.unequal) &&
                family_link::same(a.zero, nullptr), "device comparison");
        std::printf("VERIFIED %d %d WRAP BOTH ZERO MINUS_ONE DAMAGE REJECTED\n", d, n);
    }

    void frozen(const Arena& a) const {
        verify(a.compact, small);
        verify(a.bits, bits);
        verify(a.converted, actual);
        verify(a.equal, equal);
        verify(a.unequal, unequal);
        verify(a.zero, zero);
    }
};

void benchmark(const Arena& a, const Dense& data) {
    constexpr char orders[][5] = {"CEUZ", "CEZU", "EUCZ", "UZEC", "ZCUE",
                                  "ZCUE", "UZEC", "EUCZ", "CEZU"};
    GpuSensor sensor;
    for (int round = -1; round < 8; ++round) {
        for (int slot = 0; slot < 4; ++slot) {
            const char arm = orders[round+1][slot];
            if (arm == 'C') check(cudaMemset(a.batch, 255, calls*bytes));
            check(cudaDeviceSynchronize());
            sensor.sample(round, slot);
            const auto start = Clock::now();
            for (int i = 0; i < calls; ++i) {
                switch (arm) {
                    case 'C': family_link::convert(a.batch+i*words, a.compact, a.bits); break;
                    case 'E': require(family_link::same(a.converted, a.equal), "equal"); break;
                    case 'U': require(!family_link::same(a.converted, a.unequal), "unequal"); break;
                    case 'Z': require(family_link::same(a.zero, nullptr), "zero"); break;
                    default: throw std::runtime_error("unknown arm");
                }
            }
            check(cudaDeviceSynchronize());
            const double elapsed = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
            require(elapsed > 0, "invalid host duration");
            if (arm == 'C')
                for (int i = 0; i < calls; ++i) verify(a.batch+i*words, data.actual);
            std::printf("BLOCK %d %d %c %d %.6f\n", round, slot, arm, calls, elapsed);
        }
    }
}
} // namespace

int main() {
    try {
        device();
        Arena arena;
        arena.prepare();
        controls(arena);
        Dense data;
        data.prepare(arena);
        data.frozen(arena);
        benchmark(arena, data);
        data.frozen(arena);
        arena.close();
        check(cudaDeviceSynchronize());
        std::printf("PASS LINK %d\n", d);
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "FAILED LINK %d %s\n", d, error.what());
        return 1;
    }
}
#endif
