// CPU-only replay: g++ -O3 -std=c++17 check_validate.cpp validate.cpp -lgmpxx -lgmp
// Run nice -n 19 ./a.out. The reference uses ordinary GMP division by N.
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

void verify_prefix(const uint32_t*, const uint32_t*);
void verify_square(const uint32_t*, const uint32_t*, unsigned);

namespace {
constexpr unsigned m = 1U << 20;
constexpr unsigned count = 4*m;
constexpr unsigned primes[] = {907018241, 938475521, 943718401,
                               975175681, 985661441, 1053818881};
std::array<mpz_class, 22> odd_parts;

// Split a nonnegative integer into low and high halves in radix B.
void encode(const mpz_class& x, unsigned level, uint32_t* out) {
    if (!level) {
        for (unsigned f = 0; f < 6; ++f)
            out[f*count] = mpz_fdiv_ui(x.get_mpz_t(), primes[f]);
        return;
    }
    const unsigned half = 1U << (level-1);
    const unsigned bits = 53*half;
    mpz_class lower, upper, rem, high = x >> bits;
    mpz_tdiv_qr(upper.get_mpz_t(), rem.get_mpz_t(), high.get_mpz_t(),
                odd_parts[level-1].get_mpz_t());
    mpz_fdiv_r_2exp(lower.get_mpz_t(), x.get_mpz_t(), bits);
    lower += rem << bits;
    encode(lower, level-1, out);
    encode(upper, level-1, out+half);
}

template<class Check>
void must_reject(Check check) {
    try {
        check();
    } catch (const std::runtime_error&) {
        return;
    }
    throw std::runtime_error("Accepted incorrect Phi10 input");
}
}  // namespace

int main() try {
    odd_parts[0] = 79200457;
    for (unsigned i = 1; i < odd_parts.size(); ++i)
        odd_parts[i] = odd_parts[i-1]*odd_parts[i-1];
    const mpz_class B("713374297265545983033344");
    mpz_class W, seed;
    mpz_pow_ui(W.get_mpz_t(), B.get_mpz_t(), m);
    const mpz_class N = (((W-1)*W+1)*W-1)*W+1;
    mpz_ui_pow_ui(seed.get_mpz_t(), 11, 74281057);
    const mpz_class next = seed*seed % N;
    const mpz_class last = 11*(next*next) % N;
    if (seed.get_ui() != 0xddf1c4e253b8758bUL || next.get_ui() != 0x84809527a9a29c2dUL)
        throw std::runtime_error("Mismatch with seed.json");

    std::vector<uint32_t> x(6*count), y(6*count);
    encode(seed, 22, x.data());
    encode(next, 22, y.data());
    verify_prefix(x.data(), y.data());
    // Encode last-N to exercise full-size negative digits and the second
    // quotient projection in the divisibility test.
    encode(N-last, 22, x.data());
    for (unsigned i = 0; i < x.size(); ++i)
        if (x[i]) x[i] = primes[i/count]-x[i];
    verify_square(y.data(), x.data(), 11);
    for (unsigned f = 0; f < 6; ++f)
        x[f*count] = (x[f*count]+1) % primes[f];
    must_reject([&] { verify_square(y.data(), x.data(), 11); });

    std::fill(x.begin(), x.end(), 0);
    std::fill(y.begin(), y.end(), 0);
    encode(16, 0, y.data());
    const auto plain = [&] { verify_square(x.data(), y.data(), 1); };
    for (int sign : {1, -1}) {
        encode(sign*(B+4), 0, x.data());
        encode(-sign, 0, x.data()+1);
        plain();
        encode(sign*(B+5), 0, x.data());
        encode(25, 0, y.data());
        must_reject(plain);
        encode(16, 0, y.data());
    }
    encode(4, 0, x.data());
    encode(0, 0, x.data()+1);
    must_reject([&] { verify_square(x.data(), y.data(), 2); });
    for (unsigned f = 0; f < 6; ++f) {
        x[f*count] = primes[f]+4;
        must_reject(plain);
        x[f*count] = 5;
        must_reject(plain);
        x[f*count] = 4;
    }
    std::cout << "PASS Phi10 prefix, dense square, and digit checks\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
