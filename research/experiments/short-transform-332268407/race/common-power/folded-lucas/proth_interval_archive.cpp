// Batch residues of 2^m L^2. Each node keeps a fixed-point fraction
// of L/product. The input may include repeated or non-coprime moduli.
#include <cassert>
#include <cstdint>
#include <memory>
#include <gmpxx.h>

using Word = unsigned long;
static_assert(sizeof(Word) == 8);

static Word multiply(Word x, Word y, Word modulus) {
    if (modulus <= UINT32_MAX) return (x * y) % modulus;
    return static_cast<__uint128_t>(x) * y % modulus;
}

static Word evaluate(Word residue, Word modulus, Word exponent) {
    Word value = multiply(residue, residue, modulus);
    Word base = 2;
    while (exponent) {
        if (exponent & 1) value = multiply(value, base, modulus);
        exponent >>= 1;
        if (exponent) base = multiply(base, base, modulus);
    }
    return value;
}

struct Node {
    size_t begin, end;
    std::unique_ptr<Node> left, right;
    mpz_class product;
    size_t precision;

    Node(const Word *moduli, size_t first, size_t stop)
        : begin(first), end(stop), product(1) {
        if (end - begin <= 32) {
            for (size_t i = begin; i < end; ++i) {
                assert(moduli[i] > 2);
                product *= moduli[i];
            }
        } else {
            size_t mid = first + (stop - first) / 2;
            left = std::make_unique<Node>(moduli, first, mid);
            right = std::make_unique<Node>(moduli, mid, stop);
            product = left->product * right->product;
        }
        precision = mpz_sizeinbase(product.get_mpz_t(), 2) + 32;
    }

    mpz_class child_fraction(const mpz_class &fraction, const Node &child,
                             const Node &sibling) const {
        mpz_class scaled = (fraction * sibling.product) >> (precision - child.precision);
        mpz_fdiv_r_2exp(scaled.get_mpz_t(), scaled.get_mpz_t(), child.precision);
        return scaled;
    }

    void descend(const mpz_class &fraction, const Word *moduli,
                 Word exponent, Word *out) const {
        if (left) {
            left->descend(child_fraction(fraction, *left, *right), moduli, exponent, out);
            right->descend(child_fraction(fraction, *right, *left), moduli, exponent, out);
            return;
        }
        // Each floor loses < 2^-32 in units of the current remainder.
        // At a depth below 32, one final rounding is exact even at wraparound.
        mpz_class remainder = (fraction * product) >> (precision - 1);
        remainder = (remainder + 1) >> 1;
        for (size_t i = begin; i < end; ++i) {
            Word residue = mpz_fdiv_ui(remainder.get_mpz_t(), moduli[i]);
            out[i] = evaluate(residue, moduli[i], exponent);
        }
    }
};

extern "C" void project(const unsigned char *digits, size_t length, Word exponent,
                        const Word *moduli, size_t count, Word *out) {
    assert(count && count <= (1u << 24));
    mpz_class lcm;
    mpz_import(lcm.get_mpz_t(), length, -1, 1, 0, 0, digits);
    Node root(moduli, 0, count);
    mpz_class fraction = ((lcm % root.product) << root.precision) / root.product;
    root.descend(fraction, moduli, exponent, out);
}
