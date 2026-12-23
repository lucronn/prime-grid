// Sieve Phi_10(B^m) and Phi_12(B^m) in the same pass. See cyclotomic_quartets.py.
#include "quartet_pairs.h"

#include <bit>
#include <iostream>
#include <string_view>
#include <vector>

namespace {
using namespace quartet_pairs;

constexpr Word m = 1UL << 20;
constexpr Index size = four(count);
constexpr Word combined_floor = 1UL << 39;

struct Results {
    std::vector<Index> factors = std::vector<Index>(size);
    size_t hits = 0;
    size_t excluded = 0;

    void record(Index r, Word q) {
        ++hits;
        if (factors[r] == 0) {
            factors[r] = (q-1)/(2*m);
            ++excluded;
        }
    }

    void write() const {
        std::cerr << "result " << hits << ' ' << excluded << '\n';
        std::cout.write(reinterpret_cast<const char*>(factors.data()), size*sizeof(Index));
        require(bool(std::cout), "failed to write factors");
    }
};

struct Sieve {
    Search search;
    std::array<int, pairs> left, right;
    Results tenth, twelfth;
    size_t joined = 0;
    size_t matches = 0;

    Sieve() {
        for (int j = 1; j < count; ++j) {
            for (int i = 0; i < j; ++i) {
                left[two(j)+i] = i;
                right[two(j)+i] = j;
            }
        }
    }

    // Keep the individual m-th powers for the exact order checks on matches.
    // The larger exponents are 5m, 6m or 60m depending on the progression.
    template<int degree>
    void run(const Axis& axes, Word q) {
        static_assert(degree == 5 || degree == 6 || degree == 60);
        const ScaledProduct multiply(q);
        const Word unit = (Wide(1)<<64) % q;
        Axis original, powered;
        for (int i = 0; i < count; ++i) {
            original[i] = Wide(axes[i])*unit % q;
        }
        for (int bit = 0; bit < 20; ++bit) {
            for (Word& x : original) x = multiply(x, x);
        }
        for (int i = 0; i < count; ++i) {
            const Word x = original[i];
            const Word square = multiply(x,x);
            const Word fourth = multiply(square,square);
            Word y = multiply(fourth, degree == 6 ? square : x);
            if constexpr (degree == 60) {
                const Word tenth_power = multiply(y,y);
                const Word fifteenth = multiply(y,tenth_power);
                const Word thirtieth = multiply(fifteenth,fifteenth);
                y = multiply(thirtieth,thirtieth);
            }
            powered[i] = multiply(y,1);
        }
        const Powers keys(powered, q);
        search.join(keys, q, [&](Index pair, Index k, Index l) {
            ++matches;
            const Word a = multiply(original[left[pair]], original[right[pair]]);
            const Word b = multiply(original[k], original[l]);
            const Word x = multiply(a,b);
            const Word square = multiply(x,x);
            const Word fourth = multiply(square,square);
            const Index r = rank(pair,k,l);
            // x^5 = -1 also admits x = -1. x^6 = -1 also admits x^2 = -1.
            // All tests here include the Montgomery scaling of the constant 1.
            if (degree != 6 && x != q-unit && multiply(fourth,x) == q-unit)
                tenth.record(r,q);
            if (degree != 5 && square != q-unit && multiply(fourth,square) == q-unit)
                twelfth.record(r,q);
        }, degree == 60);
        ++joined;
    }

    void trial(const Axis& axes, Word q, bool combine) {
        const bool ten = (q-1)%(10*m) == 0;
        const bool twelve = (q-1)%(12*m) == 0;
        require(ten || twelve, "wrong trial progression");
        // At small q the union exponent admits too many extra matches.
        if (ten && twelve && combine && q >= combined_floor) {
            run<60>(axes,q);
        } else {
            if (ten) run<5>(axes,q);
            if (twelve) run<6>(axes,q);
        }
    }

    // Check every stored factor with a new GMP power and polynomial evaluation.
    void verify(const Axis& axes) const {
        mpz_class base, x, square, fourth;
        size_t verified = 0;
        auto check = [&](Index t, bool ten) {
            if (!t) return;
            const mpz_class q = 2*m*t+1;
            mpz_powm_ui(x.get_mpz_t(), base.get_mpz_t(), m, q.get_mpz_t());
            square = x*x % q;
            fourth = square*square % q;
            mpz_class value = fourth+1;
            if (ten) value += square-x*(square+1);
            else value -= square;
            require(value%q == 0, "GMP rejected factor");
            ++verified;
        };
        Index r = 0;
        for (int l = 3; l < count; ++l) {
            for (int k = 2; k < l; ++k) {
                for (int j = 1; j < k; ++j) {
                    const mpz_class triple = mpz_class(axes[l])*axes[k]*axes[j];
                    for (int i = 0; i < j; ++i, ++r) {
                        if (!tenth.factors[r] && !twelfth.factors[r]) continue;
                        base = triple*axes[i];
                        check(tenth.factors[r],true);
                        check(twelfth.factors[r],false);
                    }
                }
            }
        }
        require(r == size && verified == tenth.excluded+twelfth.excluded, "incomplete checks");
    }
};
}

int main(int argc, char** argv) try {
    static_assert(std::endian::native == std::endian::little);
    require(argc == 2, "expected joint or separate");
    const std::string_view mode(argv[1]);
    require(mode == "joint" || mode == "separate", "bad mode");
    Axis axes;
    for (Word& x : axes)
        require(bool(std::cin >> x) && x >= 912987 && x < (1UL<<21), "bad axis");
    std::vector<Word> primes;
    Word q;
    while (std::cin >> q) {
        require(q > (1UL<<21) && q < (1UL<<45), "bad modulus");
        require(primes.empty() || primes.back() < q, "unsorted primes");
        primes.push_back(q);
    }
    require(std::cin.eof() && !primes.empty(), "missing trial primes");
    Sieve sieve;
    auto start = Clock::now();
    for (Word prime : primes) sieve.trial(axes,prime,mode == "joint");
    auto stop = Clock::now();
    sieve.verify(axes);
    std::cerr << "timing " << std::chrono::duration<double>(stop-start).count() << ' '
              << std::chrono::duration<double>(Clock::now()-stop).count() << '\n';
    std::cerr << "pairs " << sieve.joined << ' ' << sieve.matches << '\n';
    sieve.tenth.write();
    sieve.twelfth.write();
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
