// Linked after the pinned CUDALucas kernels and its checkpoint digit routines.
#include <chrono>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

static constexpr int modulus_bits = 344700023;
static constexpr int real_words = 20 * 1024 * 1024;
static constexpr size_t byte_count = (modulus_bits + 7) / 8;
static constexpr size_t packed_count = (modulus_bits + 31) / 32;
static_assert(sizeof(unsigned) == 4);

static void export_digits(std::vector<int>& digits, std::vector<unsigned>& packed) {
    standardize_digits(digits.data(), modulus_bits, real_words);
    pack_bits(digits.data(), packed.data(), modulus_bits, real_words);
    // The modulus itself is the second digit representation of zero.
    if (packed.back() == ((1u << (modulus_bits % 32)) - 1u) &&
        std::all_of(packed.begin(), packed.end() - 1, [](unsigned x) { return x == ~0u; }))
        std::fill(packed.begin(), packed.end(), 0u);
}

static bool write_residue(const char* path, const std::vector<unsigned>& packed) {
    FILE* output = fopen(path, "wb");
    if (!output) return false;
    bool ok = fwrite(packed.data(), 1, byte_count, output) == byte_count;
    return fclose(output) == 0 && ok;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const int first = atoi(argv[1]), last = atoi(argv[2]);
    if (first < 0 || first >= last || last > modulus_bits - 2) return 1;
    const uint32_t endian = 1;
    if (*reinterpret_cast<const unsigned char*>(&endian) != 1) return 1;
    std::vector<unsigned> input(packed_count), packed(packed_count);
    FILE* file = fopen(argv[3], "rb");
    if (!file) return 2;
    bool exact = fread(input.data(), 1, byte_count, file) == byte_count && fgetc(file) == EOF;
    if (fclose(file) || !exact || input.back() >> (modulus_bits % 32)) return 2;

#ifdef COLAB_LL_HOST_LAYOUT
    // The unshifted Crandall–Fagin digit begins at ceil(i*p/n).
    std::vector<unsigned> flags(real_words / 32);
    g_size1 = flags.data();
    auto boundary = [](int i) { return (int64_t(i) * modulus_bits + real_words - 1) / real_words; };
    for (int i = 0; i < real_words; ++i) {
        if (boundary(i + 1) - boundary(i) > modulus_bits / real_words)
            flags[i / 32] |= 1u << (i % 32);
    }
#else
    cutilSafeCall(cudaSetDevice(0));
    cutilSafeCall(cudaGetDeviceProperties(&g_dev, 0));
    alloc_gpu_mem(real_words);
    write_gpu_data(modulus_bits, real_words);
#endif
    std::vector<int> digits(real_words), roundtrip;
    unpack_bits(digits.data(), input.data(), modulus_bits, real_words);
    balance_digits(digits.data(), modulus_bits, real_words);
    roundtrip = digits;
    export_digits(roundtrip, packed);
    if (packed != input) {
        fprintf(stderr, "Balanced-digit import did not reproduce the input residue.\n");
        return 3;
    }
#ifdef COLAB_LL_HOST_LAYOUT
    return write_residue("roundtrip.le", packed) ? 0 : 4;
#else
    int offset = 0;
    g_ei = 25;
    g_bc = 1;
    init_x(digits.data(), nullptr, modulus_bits, real_words, &offset);
    cutilSafeCall(cudaDeviceSynchronize());
    float max_error = 0;
    auto start = std::chrono::steady_clock::now();
    for (int i = first + 1; i <= last; ++i) {
        const bool inspect = i == first + 1 || i == last;
        const float error = lucas_square(modulus_bits, real_words, i, last, &offset, &max_error, inspect);
        if (offset || error < 0 || !(error < 0.4f)) return 5;
        if (inspect) {
            cutilSafeCall(cudaDeviceSynchronize());
            cutilSafeCall(cudaMemcpy(digits.data(), g_xint, digits.size() * sizeof(int), cudaMemcpyDeviceToHost));
            export_digits(digits, packed);
            if (i == first + 1 && !write_residue("first.le", packed)) return 6;
            if (i == last && !write_residue("last.le", packed)) return 6;
        }
    }
    double duration = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    printf("CUDALucas %s, step %d to %d, %.6f s including readback, max roundoff %.6f\n",
           g_dev.name, first, last, duration, max_error);
    return 0;
#endif
}
