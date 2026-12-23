// Paired reductions for a prime sieve on A + t B. Based on the fixed-point
// descent in proth_interval_archive.cpp, with one reciprocal per block.
#include <algorithm>
#include <cassert>
#include <ctime>
#include <memory>
#include <utility>
#include <gmpxx.h>

using Word = unsigned long;
static_assert(sizeof(Word) == 8);
constexpr size_t leaf_size = 16;
constexpr size_t guard = 16;

static size_t bits(const mpz_class &v) {
    return mpz_sizeinbase(v.get_mpz_t(), 2);
}

static mpz_class low(mpz_class v, size_t precision) {
    mpz_fdiv_r_2exp(v.get_mpz_t(), v.get_mpz_t(), precision);
    return v;
}

struct Node {
    const Word *primes;
    size_t count;
    std::unique_ptr<Node> left, right;
    mpz_class product;
    size_t precision;

    Node(const Word *p, size_t n) : primes(p), count(n), product(1) {
        if (count <= leaf_size) {
            for (size_t i = 0; i < n; ++i) product *= p[i];
        } else {
            left = std::make_unique<Node>(p, n/2);
            right = std::make_unique<Node>(p+n/2, n-n/2);
            product = left->product * right->product;
        }
        precision = bits(product) + guard;
    }

    void emit(const mpz_class &x, Word *out) const {
        for (size_t i = 0; i < count; ++i)
            out[i] = mpz_fdiv_ui(x.get_mpz_t(), primes[i]);
    }

    void exact(const mpz_class &x, Word *out) const {
        if (!left) {
            emit(x, out);
        } else {
            left->exact(x % left->product, out);
            right->exact(x % right->product, out + left->count);
        }
    }

    void scaled(const mpz_class &fraction, Word *out) const {
        if (!left) {
            // The approximation is from below, possibly wrapping around zero.
            mpz_class twice = (fraction * product) >> (precision-1);
            emit((twice + 1) >> 1, out);
            return;
        }
        mpz_class l = (fraction * right->product) >> (precision - left->precision);
        left->scaled(low(std::move(l), left->precision), out);
        mpz_class r = (fraction * left->product) >> (precision - right->precision);
        right->scaled(low(std::move(r), right->precision), out + left->count);
    }

    void paired(const mpz_class &a, const mpz_class &b, Word *out_a, Word *out_b) const {
        const size_t h = std::max(bits(a), bits(b));
        mpz_class reciprocal = (mpz_class(1) << (h+precision)) / product;
        scaled(low((a * reciprocal) >> h, precision), out_a);
        scaled(low((b * reciprocal) >> h, precision), out_b);
    }
};

// The two output columns contain A mod p, B mod p. Keep imports outside
// the measurement. All allocations for the reduction itself are timed.
extern "C" double reduce_pair(int method, const unsigned char *a, size_t na,
                              const unsigned char *b, size_t nb,
                              const Word *primes, size_t count, Word *out) {
    assert(count && count <= (1u << 28));
    mpz_class A, B;
    mpz_import(A.get_mpz_t(), na, -1, 1, 0, 0, a);
    mpz_import(B.get_mpz_t(), nb, -1, 1, 0, 0, b);
    const auto start = std::clock();
    if (method == 0) {
        for (size_t i = 0; i < count; ++i) {
            out[i] = mpz_fdiv_ui(A.get_mpz_t(), primes[i]);
            out[count+i] = mpz_fdiv_ui(B.get_mpz_t(), primes[i]);
        }
    } else if (method == 1) {
        Node tree(primes, count);
        tree.exact(A % tree.product, out);
        tree.exact(B % tree.product, out + count);
    } else if (method == 2) {
        Node tree(primes, count);
        tree.scaled(((A % tree.product) << tree.precision) / tree.product, out);
        tree.scaled(((B % tree.product) << tree.precision) / tree.product, out + count);
    } else {
        assert(method == 3);
        const size_t h = std::max(bits(A), bits(B));
        const size_t max_width = 64 - __builtin_clzl(primes[count-1]);
        // Balance the tail so we never pay for an extra near-empty block.
        const size_t blocks = 1 + (count-1)/std::max(leaf_size, 2*h/max_width);
        for (size_t j = 0; j < blocks; ++j) {
            const size_t first = count*j/blocks, end = count*(j+1)/blocks;
            Node tree(primes+first, end-first);
            if (h > 2*tree.precision) {
                tree.paired(A % tree.product, B % tree.product, out+first, out+count+first);
            } else {
                tree.paired(A, B, out+first, out+count+first);
            }
        }
    }
    return double(std::clock() - start) / CLOCKS_PER_SEC;
}
