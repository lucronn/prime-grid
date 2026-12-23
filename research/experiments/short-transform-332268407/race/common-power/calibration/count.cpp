/* Sieve equally spaced j=phase+stride*i, then prove every survivor by
 * Proth's theorem. The auxiliary full-size control only checks the sieve. */
#include <algorithm>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr uint32_t actual = 332192752;
constexpr unsigned long scale = 59604644775390625UL;

struct Row {
    uint32_t m, phase;
    std::vector<uint8_t> eligible, prime;

    void clear(uint32_t i) {
        eligible[i/8] &= ~(1U << (i%8));
    }

    void prove(uint32_t stride) {
        if (m == actual) return;
        mpz_class n, exponent, result, base=3;
        for (uint32_t i=0; i<eligible.size()*8; ++i) {
            if (!(eligible[i/8] >> (i%8) & 1)) continue;
            const uint32_t j = phase+stride*i;
            n = scale;
            n *= 6*j+1;
            if (mpz_sizeinbase(n.get_mpz_t(),2) > m || n%6 != 1)
                throw std::runtime_error("outside fixed-base Proth range");
            exponent = n << (m-1);
            n = 2*exponent+1;
            // n == 5 mod 12 and the odd multiplier is < 2^m.
            // Hence the Proth congruence is necessary as well as sufficient.
            mpz_powm(result.get_mpz_t(), base.get_mpz_t(), exponent.get_mpz_t(), n.get_mpz_t());
            if (result == n-1)
                prime[i/8] |= 1U << (i%8);
        }
    }
};

static uint32_t power(uint64_t base, uint32_t e, uint32_t p) {
    uint64_t result = 1;
    while (e) {
        if (e & 1) result = result * base % p;
        base = base*base % p;
        e >>= 1;
    }
    return result;
}

// For odd p, x+kp vanishes mod 2^bits for k=(-x)*p^-1 mod 2^bits.
// Starting with x<p, division by the power of two yields a canonical residue.
static uint32_t halve(uint32_t x, uint32_t bits, uint32_t p, uint32_t inverse) {
    const uint32_t k = (0U-x)*inverse & ((1U << bits)-1);
    return (x+uint64_t(k)*p) >> bits;
}

static void sieve(std::vector<Row> &rows, uint32_t jcount, uint32_t shift) {
    const auto samples = jcount >> shift;
    std::vector<bool> composite(jcount/2);
    for (uint32_t p=3; p<=jcount/p; p+=2) {
        if (composite[p/2]) continue;
        for (uint32_t i=p*p/2; i<jcount/2; i+=p) composite[i]=true;
    }
    for (uint32_t p=7; p<jcount; p+=2) {
        if (composite[p/2]) continue;
        // One modular inverse gives the root u = -1/(A*2^m) modulo p.
        uint32_t m = rows.front().m;
        uint32_t u = p-power((scale%p)*power(2,m,p)%p,p-2,p);
        uint32_t inverse = 1;
        for (int step=0; step<5; ++step) inverse *= 2-p*inverse;
        for (auto &row: rows) {
            u = halve(u,row.m-m,p,inverse);
            m = row.m;
            uint32_t j = u;
            while (j%6 != 1) j += p;
            j = (j-1)/6;
            if (j < row.phase) j += p*((row.phase-j+p-1)/p);
            const auto offset = halve(j-row.phase,shift,p,inverse);
            for (uint32_t i=offset; i<samples; i+=p) row.clear(i);
        }
    }
}

int main() try {
    uint32_t jcount,shift,nrows;
    if (!(std::cin>>jcount>>shift>>nrows) || shift>16 || jcount>(1U<<27) ||
        (jcount >> shift)%8 || !nrows || nrows > 256)
        throw std::invalid_argument("invalid calibration size");
    const uint32_t width = jcount >> (shift+3);
    std::vector<Row> rows(nrows);
    uint32_t previous = 0;
    for (Row &row: rows) {
        if (!(std::cin>>row.m>>row.phase) || (row.m&1) || row.m<100 ||
            (row.m>1000 && row.m!=actual) || (previous && row.m-previous>20) ||
            row.phase >= (1U<<shift))
            throw std::invalid_argument("invalid calibration row");
        previous = row.m;
        row.eligible.resize(width);
        row.prime.resize(width);
    }
    if (std::cin.get()!='\n') throw std::invalid_argument("expected input masks");
    for (Row &row: rows)
        if (!std::cin.read(reinterpret_cast<char*>(row.eligible.data()),width))
            throw std::invalid_argument("short mask");
    sieve(rows,jcount,shift);
    for (Row &row: rows) {
        row.prove(1U<<shift);
        std::cout.write(reinterpret_cast<char*>(row.eligible.data()), width);
        std::cout.write(reinterpret_cast<char*>(row.prime.data()), width);
    }
    if (!std::cout) throw std::runtime_error("write failed");
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
