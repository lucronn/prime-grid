// Right eigenvector by rows of increasing W degree. Each row is a binary
// polynomial in t. Omitted entries past degree n of row n are always zero.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
#endif

using Word = std::uint64_t;

namespace {
constexpr int stride(int n) { return n / 64 + 1; }

struct History {
    std::vector<Word> data;

    static std::size_t offset(int n) {
        std::size_t k = n / 64;
        return 32*k*(k+1) + (n%64)*(k+1);
    }
    explicit History(int n) : data(offset(n)) {}
    Word* row(int n) { return data.data() + offset(n); }
};

void shifted(Word* dst, const Word* src, int words, int shift) {
    dst += shift/64;
    int b = shift%64;
    if (!b) {
        for (int j = 0; j < words; ++j)
            dst[j] ^= src[j];
    } else {
        for (int j = 0; j < words; ++j) {
            dst[j] ^= src[j] << b;
            dst[j+1] ^= src[j] >> (64-b);
        }
    }
}

void multiply_xor(Word a, const Word* src, Word* dst, int words) {
#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
    for (int j = 0; j < words; ++j) {
        uint64x2_t pair = vreinterpretq_u64_p128(vmull_p64(a, src[j]));
        dst[j] ^= vgetq_lane_u64(pair, 0);
        dst[j+1] ^= vgetq_lane_u64(pair, 1);
    }
#else
    while (a) {
        shifted(dst, src, words, __builtin_ctzll(a));
        a &= a-1;
    }
#endif
}

struct Term {
    int delay;
    int shift;
};

// For each group keep precisely those input rows needed at a later time.
struct Stage {
    const Term* begin;
    const Term* end;
    int keep;
    History v, y;

    Stage(const Term* first, const Term* last, int precision)
        : begin(first), end(last), keep(precision-first->delay), v(keep), y(keep) {}

    void apply(int n, Word* row, History& history) {
        if (n < keep)
            std::copy_n(row, stride(n), history.row(n));
        for (auto term = begin; term != end && term->delay <= n; ++term) {
            int index = n-term->delay;
            shifted(row, history.row(index), stride(index), term->shift);
        }
    }
};

void transfer(const Word* row, int n, const Word* artin, int count, int parity,
              History& output, Word* product) {
    if (!count)
        return;
    int words = stride(2*count+1);
    std::fill_n(product, words+1, Word(0));
    for (int i = 0; i < std::min(words, stride(n)); ++i)
        if (row[i])
            multiply_xor(row[i], artin, product+i, words-i);
    for (int i = 1; i <= count; ++i) {
        int j = 2*i+parity;
        if ((product[j/64] >> (j%64)) & 1)
            output.row(n+i)[i/64] ^= Word(1) << (i%64);
    }
}

// For a left vector the reversal t^j -> t^(r-j) turns coefficient
// correlation into multiplication. Only degrees through r can be read.
void correlate(const Word* row, int r, const Word* artin, Word* product) {
    int words = stride(r);
    std::fill_n(product, words+1, Word(0));
    for (int i = 0; i < words; ++i)
        if (row[i])
            multiply_xor(row[i], artin, product+i, words-i);
}

int bit(const Word* row, int k) {
    return (row[k/64] >> (k%64)) & 1;
}

void toggle(Word* row, int k) {
    assert(k >= 0);
    row[k/64] ^= Word(1) << (k%64);
}
} // namespace

extern "C" void pole(int precision, int count, const int* offsets, const Term* terms,
                     const Word* artin, const std::uint8_t* linear, std::uint8_t* eigen) {
    std::vector<Stage> stages;
    stages.reserve(count);
    for (int j = 0; j < count; ++j)
        stages.emplace_back(terms + offsets[j], terms + offsets[j+1], precision);

    History v(precision), y(precision);
    std::vector<Word> a(stride(precision)+2), b(a.size()), product(2*a.size()+2);
    v.row(0)[0] = 1;
    for (int n = 0; n < precision; ++n) {
        Word* vn = v.row(n);
        // Solve Lambda V = M Y. The constant term of V is identically one,
        // so the coefficient of t^0 is calculated separately.
        for (int i = 1; i < n; ++i) {
            if (eigen[n-i]) {
                Word* old = v.row(i);
                for (int j = 0; j < stride(i); ++j)
                    vn[j] ^= old[j];
            }
        }
        eigen[n] = ((vn[0] >> 1) & 1) ^ linear[n];
        y.row(n)[0] ^= eigen[n];
        assert((vn[0] & 1) == (n == 0));
        std::copy_n(vn, stride(n), a.data());
        std::copy_n(y.row(n), stride(n), b.data());
        for (auto& stage : stages) {
            stage.apply(n, a.data(), stage.v);
            stage.apply(n, b.data(), stage.y);
        }
        // All positive-i outputs go to future rows, so there is no inner solve.
        int remaining = precision-n-1;
        transfer(a.data(), n, artin, remaining, 1, y, product.data());
        transfer(b.data(), n, artin, remaining, 0, v, product.data());
    }
}

// Solve L M = Y, Y (N/W) = Lambda L, with L[0] = 1.
// In row n all indices are <= n+1+bit_length(n). Leading zero rows
// of padding let the delayed products index by n+padding throughout.
extern "C" void adjoint(int precision, int count, const int* offsets, const Term* terms,
                        const Word* artin, std::uint8_t* eigen) {
    const int padding = 2+32-__builtin_clz(static_cast<unsigned>(precision));
    const int end = precision+padding;
    std::vector<Stage> stages;
    stages.reserve(count);
    for (int j = 0; j < count; ++j)
        stages.emplace_back(terms + offsets[j], terms + offsets[j+1], end);
    History left(end), to_m(end), to_n(end);
    std::vector<Word> work(3*stride(end)+4), product(stride(end)+2);
    toggle(to_m.row(padding), padding);
    for (int r = padding; r < end; ++r) {
        int n = r-padding;
        std::copy_n(to_m.row(r), stride(r), work.data());
        for (auto& stage : stages)
            stage.apply(r, work.data(), stage.v);
        correlate(work.data(), r, artin, product.data());
        for (int i = 0; i <= r && r+i < end; ++i)
            if (bit(product.data(), r-i))
                toggle(to_n.row(r+i), r-i-1);

        std::copy_n(to_n.row(r), stride(r), work.data());
        for (auto& stage : stages)
            stage.apply(r, work.data(), stage.y);
        correlate(work.data(), r, artin, product.data());
        Word* current = left.row(r);
        for (int j = 0; j <= r; ++j)
            if (bit(product.data(), r-j))
                toggle(current, j);
        eigen[n] = bit(current, 0);
        if (n && eigen[n])
            current[0] ^= 3;  // Lambda_n L(0,t), where L(0,t) = 1+t
        for (int i = 1; i < n; ++i)
            if (eigen[n-i]) {
                Word* old = left.row(i+padding);
                for (int j = 0; j < stride(i+padding); ++j)
                    current[j] ^= old[j];
            }
        assert(bit(current, 0) == (n == 0));
        for (int i = 1; i <= r && r+i < end; ++i)
            if (bit(current, i))
                toggle(to_m.row(r+i), r-i);
    }
}
