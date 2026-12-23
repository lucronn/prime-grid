/* Complete factorization on short progressions. One byte per candidate
 * distinguishes composites of even parity, primes and composites of odd parity.
 * Each prime flag is cross-checked with Proth's theorem using GMP. */
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>

struct Row {
    uint32_t m, c, count;
    uint64_t last;
    std::vector<uint64_t> residual;
    std::vector<uint32_t> tau;

    uint64_t number(uint32_t j) const {
        return 1 + ((uint64_t(c)*j + 1) << m);
    }

    void init() {
        count = 1u << std::min({16u, m-6, 53-m});
        last = number(count-1);
        if ((last >> m) >= (uint64_t(1) << m))
            throw std::runtime_error("outside Proth range");
        residual.resize(count);
        tau.assign(count,1);
        for (uint32_t j=0; j<count; ++j) residual[j]=number(j);
    }

    void divide(uint64_t p, uint64_t inverse) {
        // k*p = 1 + u*2^m.  Then u = -2^(-m) mod p, 0 <= u < p.
        // Choose the least j >= 0 with c*j+1 = u mod p.
        if (p==3 && c==6) return;
        const uint64_t k = inverse & ((uint64_t(1)<<m)-1);
        uint64_t u = (__uint128_t(k)*p-1) >> m;
        while (u%c != 1) u += p;
        for (uint64_t j=(u-1)/c; j<count; j+=p) {
            uint64_t& rest = residual[j];
            if (rest%p) throw std::runtime_error("bad progression root");
            uint32_t e=0;
            do {
                rest /= p;
                ++e;
            } while (rest%p==0);
            tau[j] *= e+1;
        }
    }

    bool prove(uint32_t j) const {
        mpz_class n = static_cast<unsigned long>(number(j));
        mpz_class a=3;
        while (true) {
            const int symbol = mpz_jacobi(a.get_mpz_t(),n.get_mpz_t());
            if (symbol == 0) return false;
            if (symbol == -1) break;
            a+=2;
            if (a>=n) throw std::runtime_error("no quadratic nonresidue");
        }
        mpz_class exponent=(n-1)/2, residue;
        mpz_powm(residue.get_mpz_t(),a.get_mpz_t(),exponent.get_mpz_t(),n.get_mpz_t());
        return residue==n-1;
    }

    void finish() {
        std::vector<char> output(count);
        for (uint32_t j=0; j<count; ++j) {
            if (residual[j]>1) tau[j]*=2;
            const bool prime=tau[j]==2;
            if (prime!=prove(j) || tau[j]%2!=0)
                throw std::runtime_error("failed Proth or nonsquare check");
            output[j]=prime ? 1 : (tau[j]/2%2 ? 2 : 0);
        }
        std::cout.write(output.data(),output.size());
    }
};

int main() {
    std::vector<Row> rows;
    for (uint32_t c: {2u,6u}) {
        for (uint32_t m=18; m<=40; m+=2) {
            Row row{};
            row.m=m;
            row.c=c;
            row.init();
            rows.push_back(std::move(row));
        }
    }
    std::vector<Row*> sorted;
    for (Row& row: rows) sorted.push_back(&row);
    std::sort(sorted.begin(), sorted.end(), [](const Row* a, const Row* b) {
        return a->last > b->last;
    });
    const uint64_t top=sorted.front()->last;
    const uint64_t end=uint64_t(std::sqrt(double(top)))+1;
    if (end*end<=top) throw std::runtime_error("incomplete factor bound");
    std::vector<bool> composite(end/2+1);
    for (uint64_t p=3; p<=end; p+=2) {
        if (composite[p/2]) continue;
        for (uint64_t i=p*p; i<=end; i+=2*p) composite[i/2]=true;
        uint64_t inverse=1;
        for (int step=0; step<6; ++step) inverse *= 2-p*inverse;
        for (Row* row: sorted) {
            if (p*p>row->last) break;
            row->divide(p,inverse);
        }
    }
    for (Row& row: rows) row.finish();
    if (!std::cout) throw std::runtime_error("short write");
}
