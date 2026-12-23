// Full-size external scalar steps for a second-sign TF18 survivor.
#include "prime_norm_window_wheel_quarticgmp.hpp"
#include <cassert>
#include <cstdio>
#include <ctime>

namespace {
using quartic_gmp::Integer;
constexpr int a = 83052291, t = 1, v = -72;
static_assert(a%2 && t == 1 && v%3 == 0);

double seconds() {
    timespec now{};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return now.tv_sec + 1e-9*now.tv_nsec;
}

unsigned power(unsigned long x, unsigned exponent, unsigned p) {
    unsigned long value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) value = value*x%p;
        x = x*x%p;
    }
    return unsigned(value);
}

void check_row() {
    // Compute N modulo each p before constructing the full integer.
    constexpr int limit = 1 << 18;
    static bool composite[limit+1];
    int primes = 0;
    for (int p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        ++primes;
        for (int j = 2*p; j <= limit; j += p) composite[j] = true;
        int residue = (int(power(2,4*a,p)) + t*int(power(2,3*a,p))
                       + v*int(power(2,2*a,p)) + 1)%p;
        if (residue < 0) residue += p;
        assert(residue);
        if (p >= 5 && p <= 61)
            assert(power(residue,p/2,p) == unsigned(p == 61 ? p-1 : 1));
    }
    assert(primes == 23000);
    std::printf("TF18 primes %d, a %d t %d v %d, first base 61\n", primes, a, t, v);
}

void multiply(mpz_ptr result, mpz_srcptr input, unsigned base, mpz_srcptr n, mpz_srcptr half) {
    mpz_mul_ui(result, input, base);
    mpz_tdiv_r(result, result, n);
    if (mpz_cmpabs(result, half) > 0) {
        if (mpz_sgn(result) > 0) mpz_sub(result, result, n);
        else mpz_add(result, result, n);
    }
}

int divide(mpz_ptr result, mpz_srcptr input, int base, mpz_srcptr n) {
    // Choose c such that input + c*N is divisible by base. A halfway
    // correction has sign opposite to the immutable input.
    int residue = int(mpz_fdiv_ui(input, base));
    int unit = int(mpz_fdiv_ui(n, base));
    int c = 0;
    while (c < base && (residue+c*unit)%base) ++c;
    assert(c < base);
    if (2*c > base || (2*c == base && mpz_sgn(input) > 0)) c -= base;
    mpz_set(result, input);
    if (c < 0) mpz_submul_ui(result, n, -c);
    else mpz_addmul_ui(result, n, c);
    mpz_divexact_ui(result, result, base);
    return c;
}
} // namespace

int main() {
    check_row();
    Integer n, half, input, result, difference;
    // Horner evaluation at X = 2^a.
    mpz_set_ui(n.value, 1);
    mpz_mul_2exp(n.value, n.value, a);
    mpz_add_ui(n.value, n.value, t);
    mpz_mul_2exp(n.value, n.value, a);
    mpz_sub_ui(n.value, n.value, -v);
    mpz_mul_2exp(n.value, n.value, 2*a);
    mpz_add_ui(n.value, n.value, 1);
    mpz_fdiv_q_2exp(half.value, n.value, 1);
    assert(mpz_fdiv_ui(n.value, 24) == 1 && mpz_sizeinbase(n.value, 2) == 4*a+1);

    gmp_randstate_t stream;
    gmp_randinit_mt(stream);
    gmp_randseed_ui(stream, 20261220533UL);
    double worst = 0;
    for (int base : {61, 122}) {
        assert(mpz_ui_kronecker(base, n.value) == -1);
        for (int sign : {1, -1}) {
            // Dense values just inside ±N/2. Set the low residue so the
            // correction has magnitude floor(base/2), including both ties.
            mpz_urandomb(input.value, stream, 4*a-13);
            for (int j = 4*a-13; j < 4*a-1; ++j) mpz_setbit(input.value, j);
            unsigned target = (base/2)*mpz_fdiv_ui(n.value, base)%base;
            unsigned offset = (target+base-mpz_fdiv_ui(input.value, base))%base;
            mpz_add_ui(input.value, input.value, offset);
            if (sign < 0) mpz_neg(input.value, input.value);
            assert(mpz_cmpabs(input.value, half.value) < 0);

            double start = seconds();
            multiply(result.value, input.value, base, n.value, half.value);
            double product = seconds()-start;
            mpz_set(difference.value, result.value);
            mpz_submul_ui(difference.value, input.value, base);
            assert(mpz_cmpabs(result.value, half.value) <= 0);
            assert(mpz_divisible_p(difference.value, n.value));

            start = seconds();
            int correction = divide(result.value, input.value, base, n.value);
            double quotient = seconds()-start;
            assert(correction == -sign*(base/2));
            mpz_mul_ui(difference.value, result.value, base);
            mpz_sub(difference.value, difference.value, input.value);
            assert(mpz_cmpabs(result.value, half.value) <= 0);
            assert(mpz_divisible_p(difference.value, n.value));

            std::printf("base %d sign %+d correction %+d product %.6f division %.6f s\n",
                        base, sign, correction, product, quotient);
            if (product > worst) worst = product;
            if (quotient > worst) worst = quotient;
        }
    }
    gmp_randclear(stream);
    std::printf("eight corrections at sample maximum %.6f s\n", 8*worst);
}
