// Independent descending sieve for the two exponents 4*l +/- 1.
// Input is the verified 250000058-bit root, little endian, without a header.
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

namespace {
constexpr int low = 83048208;
constexpr int high = 125000029;
constexpr int bytes = (high + 3) / 4;
constexpr int primes[] = {
    7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
};
constexpr int limit = 139;

int root_mod(const std::vector<uint8_t>& root, int q) {
    static_assert(bytes % 4 == 0);
    uint64_t r = 0;
    for (int i = bytes; i > 0; i -= 4) {
        uint64_t word = uint64_t(root[i - 1]) << 24 | uint64_t(root[i - 2]) << 16 |
                        uint64_t(root[i - 3]) << 8 | root[i - 4];
        r = ((r << 32) + word) % q;
    }
    return int(r);
}

int filter(int q, const std::vector<uint8_t>& root, std::vector<uint8_t>& masks) {
    bool square[limit] = {};
    for (int a = 0; a < q; ++a) square[a*a % q] = true;

    // w = (R mod 4^l)/4^l and x = 1/16^l in F_q.
    // (2z/4^l)^2 = (20 or 5) - 10x - 6(w+n)^2.
    uint8_t allowed[limit][limit];
    uint8_t previous_w[4][limit], previous_x[limit];
    for (int w = 0; w < q; ++w) {
        for (int d = 0; d < 4; ++d) previous_w[d][w] = (4*w + q - d) % q;
        previous_x[w] = 16*w % q;
        for (int x = 0; x < q; ++x) {
            unsigned mask = 0;
            for (int n = -2; n <= 1; ++n) {
                int offset = (10*x + 6*(w+n)*(w+n)) % q;
                if (square[(q + 20 - offset) % q]) mask |= 1u << (n+2);
                if ((n == -1 || n == 0) && square[(q + 5 - offset) % q])
                    mask |= 1u << (n+5);
            }
            allowed[x][w] = mask;
        }
    }

    int inverse = 1;
    for (int i = high % (q-1); i < q-1; ++i) inverse = 4*inverse % q;
    int w = root_mod(root, q) * inverse % q;
    int x = inverse * inverse % q;
    int count = 0;
    for (int l = high; l >= low; --l) {
        auto& mask = masks[high - l];
        mask &= allowed[x][w];
        count += mask != 0;
        int digit = (root[(l-1)/4] >> (2*((l-1)%4))) & 3;
        w = previous_w[digit][w];
        x = previous_x[x];
    }
    return count;
}
}

int main() {
    const auto start = std::clock();
    std::vector<uint8_t> root(bytes);
    if (std::fread(root.data(), 1, bytes, stdin) != bytes ||
        root.back() > 3 || std::getchar() != EOF) {
        std::fprintf(stderr, "Expected %d bytes with six zero padding bits.\n", bytes);
        return 2;
    }
    std::vector<uint8_t> masks(high - low + 1, 63);
    int count = 0;
    for (int q : primes) {
        count = filter(q, root, masks);
        std::fprintf(stderr, "reverse q=%d paired heights left=%d\n", q, count);
    }
    std::fprintf(stderr, "Reverse CPU seconds %.4f\n",
                 double(std::clock() - start) / CLOCKS_PER_SEC);
    return count != 0;
}
