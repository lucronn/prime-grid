// Paired preparation timings with a fixed signed image and fresh per-arm draws.
#include "gfn_draw_expand.cuh"
#include "gfn_dither_refresh.cuh"
#include "gfn_draw_input.h"
#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <sys/random.h>
#include <vector>

namespace {
constexpr unsigned n = draw_expand::size;
constexpr unsigned fields = dither_refresh::fields;
constexpr unsigned words = fields*n;
constexpr unsigned seeds128 = draw_expand::Layout<128>::seed_words;
constexpr unsigned seeds256 = draw_expand::Layout<256>::seed_words;
static_assert(n == dither_refresh::size && fields == 11 && seeds256 <= seeds128);
static_assert(fixture::cut > 0 && fixture::cut < 65536);

void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

template<class T>
struct Buffer {
    T* data = nullptr;
    explicit Buffer(size_t count) {
        check(cudaMalloc(reinterpret_cast<void**>(&data),count*sizeof(T)));
    }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() {
        if (data) cudaFree(data);
    }
    void release() {
        check(cudaFree(data));
        data = nullptr;
    }
};

void fresh(uint16_t* dst, size_t bytes) {
    auto* p = reinterpret_cast<unsigned char*>(dst);
    while (bytes) {
        const auto count = getrandom(p,bytes,0);
        if (count < 0 && errno == EINTR) continue;
        if (count < 0) throw std::runtime_error(std::strerror(errno));
        if (count == 0) throw std::runtime_error("empty getrandom read");
        p += count;
        bytes -= size_t(count);
    }
}

struct Trial {
    Buffer<uint32_t> input{words}, output{words};
    Buffer<uint16_t> seed{seeds128}, table{n};
    std::vector<uint32_t> image;
    std::vector<uint16_t> random, reference, actual;
    std::vector<uint8_t> slots;

    Trial() : image(words), random(n), reference(n), actual(n), slots(n) {
        for (unsigned j=0; j<fields; ++j)
            std::fill_n(image.data()+j*n,n,fixture::initial[j]);
        check(cudaMemcpy(input.data,image.data(),words*sizeof(uint32_t),cudaMemcpyHostToDevice));
        check(cudaDeviceSynchronize());
    }

    bool correct_image() const {
        for (unsigned j=0; j<fields; ++j) {
            const int32_t q = int32_t(fixture::primes[j]);
            uint32_t lookup[6];
            for (unsigned i=0; i<6; ++i) lookup[i] = fixture::expected[i/3][i%3][j];
            for (unsigned i=0; i<n; ++i) {
                const int32_t x = int32_t(image[j*n+i]);
                if (x <= -q || x >= q) return false;
                if (uint32_t(x < 0 ? x+q : x) != lookup[slots[i]]) return false;
            }
        }
        return true;
    }

    void verify(int arm, bool damage) {
        if (arm == 0) reference = random;
        if (arm == 1) draw_expand::expand_host<128>(random.data(),reference.data());
        if (arm == 2) draw_expand::expand_host<256>(random.data(),reference.data());
        check(cudaMemcpy(actual.data(),table.data,n*sizeof(uint16_t),cudaMemcpyDeviceToHost));
        if (actual != reference) throw std::runtime_error("draw table differs from host");

        // The last outgoing digit enters position zero with the opposite sign.
        int incoming = -int(reference.back() >= fixture::cut);
        for (unsigned i=0; i<n; ++i) {
            const int outgoing = int(reference[i] >= fixture::cut);
            slots[i] = uint8_t(3*outgoing+incoming+1);
            incoming = outgoing;
        }
        check(cudaMemcpy(image.data(),output.data,words*sizeof(uint32_t),cudaMemcpyDeviceToHost));
        if (!correct_image()) throw std::runtime_error("signed refresh differs from fixture");
        if (damage) {
            actual.back() ^= 1;
            if (actual == reference) throw std::runtime_error("undetected table corruption");
            image.front() ^= 1;
            if (correct_image()) throw std::runtime_error("undetected refresh corruption");
        }
    }

    double measure(int arm, bool warmup) {
        using Clock = std::chrono::steady_clock;
        const size_t bytes = (arm == 0 ? n : arm == 1 ? seeds128 : seeds256)*sizeof(uint16_t);
        auto* dst = arm == 0 ? table.data : seed.data;
        const auto start = Clock::now();
        fresh(random.data(),bytes);
        check(cudaMemcpy(dst,random.data(),bytes,cudaMemcpyHostToDevice));
        if (arm == 1) draw_expand::launch<128>(seed.data,table.data);
        if (arm == 2) draw_expand::launch<256>(seed.data,table.data);
        if (arm != 0) check(cudaGetLastError());
        dither_refresh::launch(input.data,nullptr,table.data,output.data,nullptr);
        check(cudaGetLastError());
        check(cudaDeviceSynchronize());
        const double ms = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        verify(arm,warmup);
        return ms;
    }

    void run() {
        for (int arm=0; arm<3; ++arm) measure(arm,true);
        int pass = 0;
        for (int repeat=0; repeat<2; ++repeat) {
            std::array<int,3> order = {0,1,2};
            do {
                double ms[3];
                for (int arm : order) ms[arm] = measure(arm,false);
                std::printf("ROW %d %d%d%d %.7f %.7f %.7f\n",
                            pass++,order[0],order[1],order[2],ms[0],ms[1],ms[2]);
            } while (std::next_permutation(order.begin(),order.end()));
        }
        table.release();
        seed.release();
        output.release();
        input.release();
    }
};
} // namespace

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    if (std::strcmp(device.name,"Tesla T4") || device.major != 7 || device.minor != 5)
        throw std::runtime_error("expected Tesla T4 with compute capability 7.5");
    check(cudaSetDevice(0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    Trial trial;
    trial.run();
    std::puts("PASS DRAW");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"Draw trial failed: %s\n",e.what());
    return 1;
}
