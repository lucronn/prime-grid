// Binary series between the shared inverse samples and the entire disk mask.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Bits = std::vector<Word>;
using Offsets = std::vector<int>;
using Table = std::array<Word, 64>;

static int words_for(int n) { return (n + 63) / 64; }

static Word spread(std::uint32_t x) {
    Word y = x;
    y = (y | (y << 16)) & 0x0000ffff0000ffffULL;
    y = (y | (y << 8)) & 0x00ff00ff00ff00ffULL;
    y = (y | (y << 4)) & 0x0f0f0f0f0f0f0f0fULL;
    y = (y | (y << 2)) & 0x3333333333333333ULL;
    return (y | (y << 1)) & 0x5555555555555555ULL;
}

static Word compact(Word y) {
    y &= 0x5555555555555555ULL;
    y = (y | (y >> 1)) & 0x3333333333333333ULL;
    y = (y | (y >> 2)) & 0x0f0f0f0f0f0f0f0fULL;
    y = (y | (y >> 4)) & 0x00ff00ff00ff00ffULL;
    y = (y | (y >> 8)) & 0x0000ffff0000ffffULL;
    return (y | (y >> 16)) & 0xffffffffULL;
}

// Add shifted copies in slabs so the accumulator stays in cache.
// Input and output have the same word count, even on uneven binary splits.
static void add_product(Bits& out, const Bits& input, const Offsets& terms, int extra = 0) {
    constexpr int block = 2048;
    const int size = int(out.size());
    for (int begin = 0; begin < size; begin += block) {
        const int end = std::min(size, begin + block);
        for (int power : terms) {
            const int shift = power + extra;
            const int offset = shift / 64;
            if (offset >= end) break;
            const int bits = shift % 64;
            int i = std::max(begin, offset);
            if (!bits) {
                for (; i < end; ++i) out[i] ^= input[i - offset];
            } else {
                if (i == offset) {
                    out[i] ^= input[0] << bits;
                    ++i;
                }
                for (; i < end; ++i) {
                    out[i] ^= (input[i - offset] << bits)
                              ^ (input[i - offset - 1] >> (64 - bits));
                }
            }
        }
    }
}

static Word low_product(Word f, Word g) {
    Word result = 0;
    while (g) {
        result ^= f << __builtin_ctzll(g);
        g &= g - 1;
    }
    return result;
}

static Bits sparse_reciprocal(const Offsets& terms, int n) {
    // For a unit f over F2, 1/f(z) = f(z) / f(z^2).
    if (n == 1) return {1};
    Bits half = sparse_reciprocal(terms, (n + 1) / 2);
    Bits expanded(words_for(n)), result(words_for(n));
    for (int i = 0; i < words_for(n); ++i)
        expanded[i] = spread(half[i / 2] >> (32 * (i % 2)));
    add_product(result, expanded, terms);
    return result;
}

struct Transform {
    Offsets even, odd, derivative;
    std::array<Table, 64> leaves{};
    bool inverse;
    int stride;

    Transform(int n, bool undo, int step = 15, bool odd_squares = false)
        : inverse(undo), stride(step) {
        Word r = 0;
        auto add = [&](int k) {
            if (k < 64) r ^= Word(1) << k;
            if (k < n) {
                (k % 2 ? odd : even).push_back(k / 2);
                if (k % 2 == 0) derivative.push_back(k);
            }
        };
        if (odd_squares) {
            // Delta(z)/z has only even powers, so its logarithmic Jacobian is one.
            for (int x = 1; x * x <= std::max(n, 64); x += 2) add(x * x - 1);
        } else if (stride == 15) {
            for (std::int64_t x = 1; x * x <= 15LL * std::max(n, 64); ++x)
                if (x * x % 15 == 1) add(int((x * x - 1) / 15));
        } else {
            // The quintic correction uses the sparse unit lambda(z)/z.
            for (int d : {1, 5})
                for (int x = 1; d * x * x <= std::max(n, 64); ++x) add(d * x * x - 1);
            for (auto* terms : {&even, &odd, &derivative})
                std::sort(terms->begin(), terms->end());
        }
        // R^64 = 1 modulo z^64. Leaves apply the exact triangular map in one word.
        std::array<Word, 64> powers{};
        powers[0] = 1;
        for (int i = 1; i < 64; ++i) powers[i] = low_product(powers[i - 1], r);
        for (int a = 0; a < 64; ++a) {
            for (int i = 0; i < 64; ++i) {
                if (inverse) {
                    Word f = powers[(1024 - a - stride * i) % 64];
                    for (int j = 0; j <= i; ++j)
                        leaves[a][j] |= ((f >> (i - j)) & 1) << i;
                } else {
                    leaves[a][i] = powers[(a + stride * i) % 64] << i;
                }
            }
        }
    }

    void recurse(Bits& input, int n, int a) const {
        if (n <= 64) {
            Word result = 0;
            for (Word v = input[0]; v; v &= v - 1)
                result ^= leaves[a % 64][__builtin_ctzll(v)];
            input[0] = result;
            return;
        }
        const int half = words_for((n + 1) / 2);
        Bits left(half), right(half);
        for (int i = 0; i < words_for(n); ++i) {
            left[i / 2] |= compact(input[i]) << (32 * (i % 2));
            right[i / 2] |= compact(input[i] >> 1) << (32 * (i % 2));
        }
        if (inverse) {
            // H_a(P)[i] = [z^i] P R^(-a-stride*i). Choose the even or odd
            // section of R*P on the branch whose exponent is odd.
            Bits changed(half);
            if (a % 2) {
                add_product(changed, left, even);
                add_product(changed, right, odd, 1);
                left.swap(changed);
            } else {
                add_product(changed, left, odd);
                add_product(changed, right, even);
                right.swap(changed);
            }
            recurse(left, (n + 1) / 2, (a + 1) / 2);
            recurse(right, n / 2, (a + stride + 1) / 2);
        } else {
            // R^a J(zR^stride). Extract squares before the one sparse product.
            recurse(left, (n + 1) / 2, a / 2);
            recurse(right, n / 2, (a + stride) / 2);
            Bits changed(half);
            if (a % 2) {
                add_product(changed, left, even);
                add_product(right, left, odd);
                left.swap(changed);
            } else {
                add_product(left, right, odd, 1);
                add_product(changed, right, even);
                right.swap(changed);
            }
        }
        for (int i = 0; i < words_for(n); ++i) {
            const int shift = 32 * (i % 2);
            input[i] = spread(left[i / 2] >> shift) | (spread(right[i / 2] >> shift) << 1);
        }
    }

    void apply(Bits& input, int n, int a) const {
        recurse(input, n, a);
        if (!inverse) {
            Bits result(input.size());
            add_product(result, input, derivative);
            result.swap(input);
        }
        if (n % 64) input.back() &= (Word(1) << (n % 64)) - 1;
    }
};

static Bits correction(int n, int exponent) {
    Offsets triangular;
    for (int i = 0; i * (i + 1) / 2 < n; ++i) triangular.push_back(i * (i + 1) / 2);
    Transform reverse(n, true, 1);
    Bits polynomial(words_for(n));
    add_product(polynomial, sparse_reciprocal(triangular, n), reverse.derivative);
    reverse.apply(polynomial, n, exponent + 1);

    // Recompose all coefficients. The target product is exactly one modulo z^n.
    Bits composed = polynomial;
    Transform(n, false, 1).recurse(composed, n, exponent);
    Bits check(words_for(n));
    add_product(check, composed, triangular);
    if (n % 64) check.back() &= (Word(1) << (n % 64)) - 1;
    check[0] ^= 1;
    if (std::any_of(check.begin(), check.end(), [](Word v) { return v != 0; }))
        throw std::runtime_error("Quintic correction failed recomposition");
    return polynomial;
}

static Offsets triangular_offsets(int n, int stride) {
    Offsets terms;
    for (std::int64_t i = 0; ; ++i) {
        auto degree = stride * i * (i + 1) / 2;
        if (degree >= n) break;
        terms.push_back(int(degree));
    }
    return terms;
}

// Build psi^a one binary digit at a time, halving the precision before squaring.
static Bits triangular_power(int n, int exponent) {
    Bits value(words_for(n));
    if (!exponent || n == 1) {
        value[0] = 1;
        return value;
    }
    Bits half = triangular_power((n + 1) / 2, exponent / 2);
    for (int i = 0; i < words_for(n); ++i)
        value[i] = spread(half[i / 2] >> (32 * (i % 2)));
    if (exponent % 2 == 0) return value;
    Bits product(value.size());
    add_product(product, value, triangular_offsets(n, 1));
    return product;
}

// Each row gives the response of one inverse-Delta coefficient to every
// possible single mark in its residue class, in order of decreasing label.
static int probe_rows(int n, int exponent, int step, int count) {
    if (n < 64 || n % 64 || n > (1 << 24) || exponent <= 0 || step < 8
        || (step & (step - 1)) != 0 || count < 1 || count > 64) return 2;
    Bits value = triangular_power(n, exponent);
    Bits product(value.size());
    Offsets shifts = triangular_offsets(n, step);
    // Raising the exponent by step also moves the observation down by step/8.
    for (int& degree : shifts) degree += step / 8;
    std::vector<unsigned char> bytes(n / 8);
    for (int row = 0; row < count; ++row) {
        for (int i = 0; i < n / 8; ++i) bytes[i] = value[i / 8] >> (8 * (i % 8));
        std::cout.write(reinterpret_cast<const char*>(bytes.data()), n / 8);
        if (!std::cout) return 4;
        if (row + 1 < count) {
            std::fill(product.begin(), product.end(), 0);
            add_product(product, value, shifts);
            value.swap(product);
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    const std::string mode = argv[1];
    const int n = std::stoi(argv[2]);
    if (mode == "probe-rows" && argc == 6)
        return probe_rows(n, std::stoi(argv[3]), std::stoi(argv[4]), std::stoi(argv[5]));
    const bool delta = mode == "delta" || mode == "inverse-delta";
    if (n <= 0 || n > (delta ? 1 << 27 : 71582789)) return 2;
    const int bytes = (n + 7) / 8;
    std::vector<unsigned char> data(bytes);
    Bits input(words_for(n));
    if (mode == "correction" && argc == 4) {
        const int exponent = std::stoi(argv[3]);
        if (exponent < 0 || exponent >= (1 << 27)) return 2;
        input = correction(n, exponent);
    } else {
        if (argc != 3 || (!delta && mode != "samples" && mode != "marks" && mode != "initial"))
            return 2;
        if (!std::cin.read(reinterpret_cast<char*>(data.data()), bytes)) return 3;
        for (int i = 0; i < bytes; ++i) input[i / 8] |= Word(data[i]) << (8 * (i % 8));
        if (delta) {
            Transform(n, mode == "inverse-delta", 1, true).recurse(input, n, 0);
            if (n % 64) input.back() &= (Word(1) << (n % 64)) - 1;
        } else {
            Transform(n, mode != "marks").apply(input, n, mode == "samples" ? 1 : 0);
        }
    }
    for (int i = 0; i < bytes; ++i) data[i] = input[i / 8] >> (8 * (i % 8));
    std::cout.write(reinterpret_cast<const char*>(data.data()), bytes);
    return std::cout ? 0 : 4;
}
