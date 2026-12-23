// Build with -std=c++20, the project include path, GMP, MPFR and libcrypto.
// Reuse the independent five-diagonal projection without running its CLI.
#define main square_projection_main
#include "square_projection.cpp"
#undef main

#include <mpfr.h>
#include <openssl/sha.h>

namespace {
constexpr long P = 337223773;
constexpr size_t width = (P + 7) / 8;

struct Leading {
    long bits;
    unsigned long word;
    bool operator==(const Leading&) const = default;
};

// Bound log2(3)*2^i and then 2^(fraction+63) in the same direction.
// Equal integer outputs from both directions certify the first 64 bits.
Leading leading(int i, mpfr_rnd_t direction) {
    mpfr_t value;
    mpfr_init2(value, 192);
    mpfr_set_ui(value, 3, direction);
    mpfr_log2(value, value, direction);
    mpfr_mul_2ui(value, value, i, direction);
    const long bits = 1 + mpfr_get_si(value, MPFR_RNDD);
    mpfr_sub_si(value, value, bits-64, direction);
    mpfr_exp2(value, value, direction);
    const auto word = mpfr_get_ui(value, MPFR_RNDD);
    mpfr_clear(value);
    return {bits, word};
}

void check_exact_power(const Big& x, int i) {
    const auto bound = leading(i, MPFR_RNDD);
    require(bound == leading(i, MPFR_RNDU), "ambiguous leading word");
    require(mpz_sizeinbase(x.get_mpz_t(), 2) == size_t(bound.bits), "power length");
    require(outside(x, bound.bits).high == bound.word, "leading word");
    unsigned long low = 3;
    for (int j=0; j<i; ++j) low *= low; // Arithmetic modulo 2^64.
    require(x.get_ui() == low, "trailing word");
    require((bound.bits > P) == (i == 28), "first wrap");
    for (unsigned long modulus : {1000000007UL, 4294967291UL, 2305843009213693951UL}) {
        unsigned long r = 3;
        for (int j=0; j<i; ++j) r = Wide(r) * r % modulus;
        require(mpz_fdiv_ui(x.get_mpz_t(), modulus) == r, "unreduced checksum");
    }
}

void report(const Big& x, int i, bool projected) {
    const size_t bits = mpz_sizeinbase(x.get_mpz_t(), 2);
    const size_t bytes = (bits+7)/8;
    std::vector<unsigned char> raw(width, 0);
    size_t count = 0;
    mpz_export(raw.data()+width-bytes, &count, 1, 1, 1, 0, x.get_mpz_t());
    require(count == bytes, "invalid raw size");
    const Words words = outside(x, P);
    unsigned char digest[SHA256_DIGEST_LENGTH];
    require(SHA256(raw.data(), width, digest), "SHA256 failed");
    std::printf("{\"i\":%d,\"bits\":%zu,\"high64\":\"%016lX\",\"low64\":\"%016lX\","
                "\"projected\":%s,\"sha256\":\"", i, bits, words.high, words.low,
                projected ? "true" : "false");
    for (auto b : digest) std::printf("%02x", b);
    std::printf("\"}\n");
    std::fflush(stdout);
}
}

int main() try {
    Big x;
    mpz_ui_pow_ui(x.get_mpz_t(), 3, 1UL << 27);
    check_exact_power(x, 27);
    report(x, 27, false);
    const Big m = (Big(1) << P) - 1;
    for (int i : {28, 29}) {
        auto expected = project(x, P, 1);
        require(expected.has_value(), "independent diagonal projection ambiguous");
        Big y = x * x;
        if (i == 28) check_exact_power(y, i);
        Big high = y >> P;
        mpz_fdiv_r_2exp(y.get_mpz_t(), y.get_mpz_t(), P);
        y += high;
        if (y >= m) {
            y -= m;
            ++high;
        }
        require(y >= 0 && y < m, "noncanonical residue");
        for (unsigned long d : {1000000007UL, 4294967291UL, 2305843009213693951UL}) {
            const auto input = mpz_fdiv_ui(x.get_mpz_t(), d);
            const auto quotient = mpz_fdiv_ui(high.get_mpz_t(), d);
            const auto base = mpz_fdiv_ui(m.get_mpz_t(), d);
            const auto residue = mpz_fdiv_ui(y.get_mpz_t(), d);
            require(Wide(input)*input % d == (Wide(quotient)*base+residue) % d,
                    "modular square checksum");
        }
        require(*expected == outside(y, P), "five-diagonal projection mismatch");
        report(y, i, true);
        x.swap(y);
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 1;
}
