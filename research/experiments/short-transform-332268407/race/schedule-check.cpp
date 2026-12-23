#include <gmpxx.h>
#include <iostream>
#include <limits>

using Big = mpz_class;
#include "recode.h"

constexpr unsigned p = 332268407, bound = 2000000, shift = 15543;
// Its large subgroup of order 500000003 keeps the final control nontrivial.
constexpr unsigned long modulus = 1000000007;

// Build the LCM independently of the primorial used by stage_one().
Big reference_exponent() {
    std::vector<bool> composite(bound + 1);
    Big result = 2ul * p;
    for (unsigned prime = 2; prime <= bound; ++prime) {
        if (composite[prime]) continue;
        for (unsigned i = 2 * prime; i <= bound; i += prime) composite[i] = true;
        unsigned power = prime;
        while (power <= bound / prime) power *= prime;
        result *= power;
    }
    return result;
}

unsigned long direct_power(unsigned long base, const Big& power) {
    const Big m = modulus, b = base;
    Big result;
    mpz_powm(result.get_mpz_t(), b.get_mpz_t(), power.get_mpz_t(), m.get_mpz_t());
    return result.get_ui();
}

struct Counts {
    unsigned events = 0, first_copies = 0, products = 0, squares = 0;
    unsigned minimum = std::numeric_limits<unsigned>::max();

    void collect(const std::array<unsigned, 5>& uses) {
        for (unsigned i = 1; i <= 4; ++i) {
            minimum = std::min(minimum, uses[i]);
            events += uses[i];
            // capture.h copies the first value only for nonsingleton buckets.
            if (uses[i] >= 2) ++first_copies;
        }
    }

    void report(const char* method, unsigned blocks) const {
        const unsigned taps = events - first_copies;
        const unsigned total = taps + products + blocks - 1;
        std::cout << method << " events=" << events << " minimum_uses=" << minimum
                  << " first_copies=" << first_copies << " captured_products=" << taps
                  << " fold_products=" << products << " combine_products=" << blocks - 1
                  << " products=" << total << " squares=" << squares
                  << " additional_operations=" << total + squares << '\n';
    }
};

void check(const Big& e, unsigned width) {
    const unsigned bits = mpz_sizeinbase(e.get_mpz_t(), 2);
    const auto initial = direct_power(3, Big(1) << shift);
    unsigned long x = initial, accumulated = 1;
    Counts optimized, window;
    unsigned blocks = 0, next_window = 0;
    for (unsigned start = 0; start < bits; start += width) {
        ++blocks;
        const unsigned n = std::min(width, bits - start);
        const auto digits = recode(e, start, n);
        std::array<unsigned, 5> uses{}, windows{};
        std::array<Big, 5> masks{};
        std::array<unsigned long, 5> u{0, 1, 1, 1, 1};
        const auto seed = x;
        for (unsigned j = 0; j < n; ++j) {
            const auto b = digits.at(j);
            if (b != 0) {
                ++uses.at(b);
                mpz_setbit(masks[b].get_mpz_t(), j);
                u[b] = u[b] * x % modulus;
            }
            x = x * x % modulus;
        }
        optimized.collect(uses);
        Big reconstructed = 0;
        for (unsigned i = 1; i <= 4; ++i) {
            reconstructed += masks[i] * coefficients[i];
        }
        Big target = e >> start;
        mpz_fdiv_r_2exp(target.get_mpz_t(), target.get_mpz_t(), n);
        if (target != reconstructed) throw std::runtime_error("block exponent mismatch");

        joint_power([&](unsigned d, unsigned s) { u[d] = u[s]; },
                    [&](unsigned d, unsigned s) {
                        u[d] = u[d] * u[s] % modulus;
                        ++optimized.products;
                    },
                    [&](unsigned d) {
                        u[d] = u[d] * u[d] % modulus;
                        ++optimized.squares;
                    });
        if (u[1] != direct_power(seed, target)) throw std::runtime_error("fold mismatch");
        accumulated = accumulated * u[1] % modulus;

        // Count ordinary width-three windows with cross-block lookahead.
        // Each event is assigned to the block containing its low bit.
        while (next_window < start + n) {
            if (!mpz_tstbit(e.get_mpz_t(), next_window)) {
                ++next_window;
                continue;
            }
            const unsigned bucket = 1 + mpz_tstbit(e.get_mpz_t(), next_window + 1)
                                      + 2 * mpz_tstbit(e.get_mpz_t(), next_window + 2);
            ++windows[bucket];
            next_window += 3;
        }
        window.collect(windows);
        window.products += 6; // Three suffix updates, two suffix products, final multiply.
        ++window.squares;
    }
    if (accumulated != direct_power(initial, e) || accumulated <= 1)
        throw std::runtime_error("combined control mismatch or degenerate control");
    std::cout << "PASS width=" << width << " blocks=" << blocks
              << " exact_blocks=" << blocks << " checked_folds=" << blocks
              << " combined_mod_" << modulus << '=' << accumulated << '\n';
    window.report("width3", blocks);
    optimized.report("recoded", blocks);
}

int main() try {
    const Big e = stage_one(p, bound);
    if (e != reference_exponent()) throw std::runtime_error("LCM mismatch");
    std::cout << "PASS p=" << p << " bound=" << bound << " shift=" << shift
              << " bits=" << mpz_sizeinbase(e.get_mpz_t(), 2)
              << " low64=" << std::hex << e.get_ui() << std::dec << '\n';
    check(e, 2048);
    check(e, 8192);
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
