// Base-3 PRP for M332268407. The checkpoint pair is compatible with
// the 64-step Gerbicz-Li blocks of the Mac's unshifted Marin test.
#include <cuda_runtime.h>
#include <cufft.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

constexpr int p = 332268407;
constexpr int n = 20 * 1024 * 1024;
constexpr int bins = n / 2 + 1;
constexpr int group = 64;
constexpr int phase = p % group;
constexpr int threads = 256;
using Clock = std::chrono::steady_clock;

static void check(int status, int line) {
    if (status) {
        std::fprintf(stderr, "CUDA or cuFFT error %d at line %d\n", status, line);
        std::exit(2);
    }
}
#define CHECK(x) check((x), __LINE__)

template<class T> T* allocate(size_t count) {
    T* ptr = nullptr;
    CHECK(cudaMalloc(&ptr, count * sizeof(T)));
    return ptr;
}

__host__ __device__ int position(int i) {
    return int((int64_t(i) * p + n - 1) / n);
}

__global__ void initialize(double2* weights, unsigned char* widths) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int bit = position(i);
    const int64_t delta = int64_t(bit) * n - int64_t(i) * p;
    const double w = exp2(double(delta) / n);
    weights[i] = make_double2(w, 1.0 / (n * w));
    widths[i] = position(i + 1) - bit;
}

__global__ void multiply_bins(double2* a, const double2* b) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= bins) return;
    const double2 x = a[i], y = b[i];
    a[i] = make_double2(x.x * y.x - x.y * y.y, x.x * y.y + x.y * y.x);
}

__host__ __device__ int center(int64_t value, int width, int64_t& carry) {
    const int radix = 1 << width;
    const int64_t biased = value + carry + radix / 2;
    carry = biased >> width;
    return int(biased & (radix - 1)) - radix / 2;
}

// Carry within four adjacent digits, then pass each group's final carry
// to its cyclic successor. Monitor every coefficient before any scaling.
__global__ void decompose(const double* raw, const double2* weights, const unsigned char* widths,
                          int* digits, int64_t* carries, int scale, unsigned* max_error) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    int64_t c = 0;
    float error = 0;
    #pragma unroll
    for (int j = 0; j < 4; ++j) {
        const int i = 4 * t + j;
        double value = raw[i] * weights[i].y;
        if (!(fabs(value) < 0x1p50)) {
            error = 1.0f;
            value = 0;
        }
        const int64_t nearest = __double2ll_rn(value);
        error = fmaxf(error, float(fabs(value - double(nearest))));
        digits[i] = center(nearest * scale, widths[i], c);
    }
    carries[t] = c;
    for (int shift = 16; shift; shift >>= 1)
        error = fmaxf(error, __shfl_down_sync(0xffffffffu, error, shift));
    if ((t & 31) == 0) atomicMax(max_error, __float_as_uint(error));
}

__global__ void inject(double* data, const double2* weights, const unsigned char* widths,
                       const int* digits, const int64_t* carries) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    int64_t c = carries[t ? t - 1 : n / 4 - 1];
    #pragma unroll
    for (int j = 0; j < 3; ++j) {
        const int i = 4 * t + j;
        data[i] = center(digits[i], widths[i], c) * weights[i].x;
    }
    const int last = 4 * t + 3;
    data[last] = (digits[last] + c) * weights[last].x;
}

__global__ void unpack(const double* data, const double2* weights, int* digits) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    digits[i] = __double2int_rn(data[i] / weights[i].x);
}

__global__ void reweight(double* data, const double2* weights, const int* digits) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    data[i] = digits[i] * weights[i].x;
}

struct Engine {
    double2* weights = allocate<double2>(n);
    unsigned char* widths = allocate<unsigned char>(n);
    double2* a = allocate<double2>(bins);
    double2* b = allocate<double2>(bins);
    int* digits = allocate<int>(n);
    int64_t* carries = allocate<int64_t>(n / 4);
    unsigned* max_error = allocate<unsigned>(1);
    cufftHandle forward, backward;
    std::vector<int> host = std::vector<int>(n);

    Engine() {
        CHECK(cudaMemset(max_error, 0, sizeof(unsigned)));
        initialize<<<n / threads, threads>>>(weights, widths);
        CHECK(cufftPlan1d(&forward, n, CUFFT_D2Z, 1));
        CHECK(cufftPlan1d(&backward, n, CUFFT_Z2D, 1));
    }

    void multiply(double* dst, double* other, int scale = 1) {
        CHECK(cufftExecD2Z(forward, dst, a));
        if (other != dst) CHECK(cufftExecD2Z(forward, other, b));
        multiply_bins<<<(bins + threads - 1) / threads, threads>>>(a, other == dst ? a : b);
        CHECK(cufftExecZ2D(backward, a, dst));
        decompose<<<n / (4 * threads), threads>>>(dst, weights, widths, digits, carries, scale, max_error);
        inject<<<n / (4 * threads), threads>>>(dst, weights, widths, digits, carries);
        CHECK(cudaGetLastError());
    }

    float roundoff() {
        float error;
        CHECK(cudaMemcpy(&error, max_error, sizeof(error), cudaMemcpyDeviceToHost));
        if (!(error >= 0 && error < 0.32f)) {
            std::fprintf(stderr, "Roundoff failed at %.9f\n", error);
            std::exit(3);
        }
        return error;
    }

    void restore(const char* name, double* data) {
        std::vector<uint8_t> bytes((p + 7) / 8);
        FILE* f = std::fopen(name, "rb");
        if (!f) std::exit(7);
        const bool exact = std::fread(bytes.data(), 1, bytes.size(), f) == bytes.size()
                        && std::fgetc(f) == EOF && !std::ferror(f);
        if (std::fclose(f) || !exact) std::exit(7);

        // Read from the least significant byte of the canonical big-endian pair.
        size_t pos = bytes.size();
        unsigned word = 0, used = 0;
        int64_t carry = 0;
        for (int i = 0; i < n; ++i) {
            const int width = position(i + 1) - position(i);
            while (used < width) {
                word |= unsigned(bytes.at(--pos)) << used;
                used += 8;
            }
            host[i] = center(word & ((1u << width) - 1), width, carry);
            word >>= width;
            used -= width;
        }
        if (pos || word) std::exit(7);
        host[0] += int(carry);  // 2^p = 1 modulo the Mersenne candidate.
        CHECK(cudaMemcpy(digits, host.data(), n * sizeof(int), cudaMemcpyHostToDevice));
        reweight<<<n / threads, threads>>>(data, weights, digits);
        CHECK(cudaGetLastError());
        if (encode(data) != bytes) {
            std::fprintf(stderr, "Checkpoint round trip failed for %s\n", name);
            std::exit(7);
        }
    }

    std::vector<uint8_t> encode(const double* data) {
        unpack<<<n / threads, threads>>>(data, weights, digits);
        CHECK(cudaMemcpy(host.data(), digits, n * sizeof(int), cudaMemcpyDeviceToHost));
        // Convert signed digits to unsigned, folding the carry at bit p into bit 0.
        int carry = 0;
        do {
            for (int i = 0; i < n; ++i) {
                const int width = position(i + 1) - position(i);
                const int v = host[i] + carry;
                host[i] = v & ((1 << width) - 1);
                carry = v >> width;
            }
        } while (carry);
        std::vector<uint8_t> bytes((p + 7) / 8);
        bool ones = true, zero = true;
        unsigned word = 0, used = 0;
        size_t pos = bytes.size();
        for (int i = 0; i < n; ++i) {
            const int width = position(i + 1) - position(i);
            ones &= host[i] == (1 << width) - 1;
            zero &= host[i] == 0;
            word |= unsigned(host[i]) << used;
            used += width;
            while (used >= 8) {
                bytes.at(--pos) = uint8_t(word);
                word >>= 8;
                used -= 8;
            }
        }
        if (used) bytes.at(--pos) = uint8_t(word);
        if (ones || zero || pos) std::exit(4);
        return bytes;
    }
};

void save(const std::string& name, const std::vector<uint8_t>& data) {
    FILE* f = std::fopen(name.c_str(), "wb");
    if (!f || std::fwrite(data.data(), 1, data.size(), f) != data.size() || std::fclose(f))
        std::exit(5);
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (argc != 2 && argc != 3) return 1;
    const bool restart = argc == 3;
    const int last = std::atoi(argv[1]);
    if (last <= 8695 || last > 2500000 || last % group != phase) return 1;
    if (restart && (std::string(argv[2]) != "8695" || last <= 9271 || (last - 9271) % 2048)) return 1;
    CHECK(cudaSetDevice(0));
    Engine gpu;
    double* x = allocate<double>(n);
    double* product = allocate<double>(n);
    double* prior = allocate<double>(n);
    const auto start = Clock::now();
    int iter = restart ? 8695 : phase;
    if (restart) {
        gpu.restore("x-8695.bin", x);
        gpu.restore("d-8695.bin", product);
        std::printf("RESTORED 8695 %.8f\n", gpu.roundoff());
    } else {
        const double seed = 3.0;
        CHECK(cudaMemset(x, 0, n * sizeof(double)));
        CHECK(cudaMemcpy(x, &seed, sizeof(seed), cudaMemcpyHostToDevice));
        for (int i = 0; i < phase; ++i) gpu.multiply(x, x);
        CHECK(cudaMemcpy(product, x, n * sizeof(double), cudaMemcpyDeviceToDevice));
        save("x-55.bin", gpu.encode(x));
        std::printf("REFERENCE 55 %.8f\n", gpu.roundoff());
    }
    int target = last;
    const int seed_checks[] = {4279, 4599, 8695};
    const int restart_checks[] = {9207, 9271};
    const int* checks = restart ? restart_checks : seed_checks;
    const int count = restart ? 2 : 3;
    for (int part = 0; part < count + 2; ++part) {
        int limit = part < count ? checks[part] : target + (part - count) * group;
        while (iter < limit) {
            const int end = std::min(iter + 2048, limit);
            while (iter < end) {
                for (int j = 0; j < group; ++j) gpu.multiply(x, x);
                iter += group;
                if (iter == end) CHECK(cudaMemcpy(prior, product, n * sizeof(double), cudaMemcpyDeviceToDevice));
                gpu.multiply(product, x);
                if (iter % 512 == phase) gpu.roundoff();
            }
            for (int j = 1; j <= group; ++j)
                gpu.multiply(prior, prior, j == group - phase ? 3 : 1);
            const float error = gpu.roundoff();
            const auto checked = gpu.encode(product);
            if (gpu.encode(prior) != checked) {
                std::fprintf(stderr, "Gerbicz-Li mismatch at %d\n", iter);
                return 6;
            }
            const double arithmetic = std::chrono::duration<double>(Clock::now() - start).count();
            if (part == count && arithmetic >= 238.0) target = limit = iter;
            if (iter == limit) {
                save("x-" + std::to_string(iter) + ".bin", gpu.encode(x));
                save("d-" + std::to_string(iter) + ".bin", checked);
            }
            const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
            std::printf("CHECK %d %.8f %.6f\n", iter, error, seconds);
        }
    }
    std::printf("TARGET %d\n", target);
}
