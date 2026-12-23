// Compare one joint Lucas update with k independent Mersenne updates.
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>

using Integer = mpz_class;
using Polynomial = std::vector<Integer>;
using Exponents = std::vector<unsigned>;

Integer power_of_two(unsigned bits) {
    return Integer(1) << bits;
}

Integer evaluate(const Polynomial &poly, unsigned bits) {
    Integer result = 0;
    for (auto it = poly.rbegin(); it != poly.rend(); ++it) {
        result <<= bits;
        result += *it;
    }
    return result;
}

Integer gcd(const Integer &a, const Integer &b) {
    Integer result;
    mpz_gcd(result.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return result;
}

struct Packet {
    unsigned k, width, bits;
    Integer modulus, odd_product = 1, gap, carry_bound = 1;
    std::vector<Polynomial> reductions;
    Polynomial limbs;
    Integer square, high, limb, carry;
    unsigned corrections = 0;

    explicit Packet(const Exponents &exponents)
        : k(exponents.size()), width(exponents.back()), bits(k * width), limbs(k) {
        Polynomial q{1};
        unsigned padding = 0;
        for (unsigned p : exponents) {
            unsigned offset = width - p;
            padding += offset;
            odd_product *= power_of_two(p) - 1;
            Polynomial next(q.size() + 1);
            for (unsigned i = 0; i < q.size(); ++i) {
                next[i] -= q[i] << offset;
                next[i + 1] += q[i];
            }
            q.swap(next);
        }
        modulus = evaluate(q, width);
        assert(modulus == (odd_product << padding));
        gap = power_of_two(bits) - modulus;

        // Each row is the remainder of Z^(k+j) modulo q(Z).
        Polynomial row(k);
        row.back() = 1;
        for (unsigned j = 0; j < k; ++j) {
            Integer top = row.back();
            for (unsigned i = k - 1; i > 0; --i)
                row[i] = row[i - 1] - top * q[i];
            row[0] = -top * q[0];
            reductions.push_back(row);
        }
        for (unsigned i = 0; i < k; ++i) {
            Integer bound = 1;
            for (const auto &coefficients : reductions)
                bound += abs(coefficients[i]);
            carry_bound = std::max(carry_bound, bound);
        }
        if (4 * carry_bound * gap >= power_of_two(bits))
            throw std::invalid_argument("packet too wide for one correction");
    }

    void step(Integer &state) {
        square = state * state;
        mpz_fdiv_q_2exp(high.get_mpz_t(), square.get_mpz_t(), bits);
        mpz_fdiv_r_2exp(state.get_mpz_t(), square.get_mpz_t(), bits);
        for (auto &value : limbs) value = 0;
        for (const auto &row : reductions) {
            mpz_fdiv_r_2exp(limb.get_mpz_t(), high.get_mpz_t(), width);
            high >>= width;
            for (unsigned i = 0; i < k; ++i)
                mpz_addmul(limbs[i].get_mpz_t(), limb.get_mpz_t(), row[i].get_mpz_t());
        }
        high = limbs.back();
        for (unsigned i = k - 1; i > 0; --i) {
            high <<= width;
            high += limbs[i - 1];
        }
        state += high;
        mpz_fdiv_q_2exp(carry.get_mpz_t(), state.get_mpz_t(), bits);
        mpz_fdiv_r_2exp(state.get_mpz_t(), state.get_mpz_t(), bits);
        mpz_addmul(state.get_mpz_t(), carry.get_mpz_t(), gap.get_mpz_t());
        if (state < 0) {
            state += modulus;
            ++corrections;
        } else if (state >= modulus) {
            state -= modulus;
            ++corrections;
        }
        state -= 2;
        if (state < 0) state += modulus;
    }
};

struct Separate {
    Exponents powers;
    std::vector<Integer> moduli, states;
    Integer square, high;

    Separate(const Exponents &ps, const Integer &seed) : powers(ps) {
        for (auto p : powers) {
            moduli.push_back(power_of_two(p) - 1);
            states.push_back(seed % moduli.back());
        }
    }
    void step(unsigned i) {
        Integer &s = states[i];
        square = s * s;
        mpz_fdiv_q_2exp(high.get_mpz_t(), square.get_mpz_t(), powers[i]);
        mpz_fdiv_r_2exp(s.get_mpz_t(), square.get_mpz_t(), powers[i]);
        s += high;
        s -= 2;
        if (s >= moduli[i]) s -= moduli[i];
        if (s < 0) s += moduli[i];
    }
};

void verify() {
    gmp_randclass random(gmp_randinit_mt);
    random.seed(26557);
    unsigned checked = 0, corrected = 0, steps = 0, winners = 0;
    for (unsigned k = 2; k <= 11; ++k) {
        for (unsigned rep = 0; rep < 12; ++rep) {
            unsigned width = 16 * k * k + 1;
            Exponents powers{width};
            while (powers.size() < k) {
                Integer offset = random.get_z_range(5 * k);
                unsigned p = width - offset.get_ui();
                if (std::find(powers.begin(), powers.end(), p) == powers.end())
                    powers.push_back(p);
            }
            std::sort(powers.begin(), powers.end());
            Packet group(powers);
            const auto &q = group.modulus;
            std::vector<Integer> samples{0, 1, 2, q - 1, q - 2, q / 2, q / 2 + 1};
            for (unsigned i = 0; i < 64; ++i)
                samples.push_back(random.get_z_range(q));
            for (const Integer &seed : samples) {
                Integer state = seed;
                group.step(state);
                Integer value = seed * seed - 2;
                Integer reference;
                mpz_mod(reference.get_mpz_t(), value.get_mpz_t(), q.get_mpz_t());
                assert(state == reference);
                assert((state - value) % group.odd_product == 0);
                ++checked;
            }
            corrected += group.corrections;
        }
    }
    std::cout << "differential checks " << checked << " corrections " << corrected << "\n";
    for (const Exponents &ps : std::vector<Exponents>{
             {89, 107}, {107, 127}, {127, 131, 137, 139}, {149, 151, 157},
             {607, 613, 617, 619, 631, 641, 643, 647}, {2203, 2207}, {4421, 4423}}) {
        Packet group(ps);
        Integer state = 4, lower;
        Separate direct(ps, state);
        for (unsigned j = 1; j <= ps.back(); ++j) {
            group.step(state);
            ++steps;
            if (j == ps.front() - 1) lower = gcd(group.odd_product, Integer(state - 2));
            for (unsigned i = 0; i < ps.size(); ++i) {
                if (j > ps[i] - 2) continue;
                direct.step(i);
                assert(state % direct.moduli[i] == direct.states[i]);
            }
        }
        Integer upper = gcd(group.odd_product, Integer(state - 2));
        Integer expected = 1;
        for (unsigned i = 0; i < ps.size(); ++i) {
            if (direct.states[i] == 0) {
                ++winners;
                expected *= direct.moduli[i];
            }
        }
        assert(upper == lower * expected);
        std::cout << "complete " << ps.front() << "-" << ps.back() << " hits";
        for (unsigned i = 0; i < ps.size(); ++i)
            if (direct.states[i] == 0) std::cout << " " << ps[i];
        std::cout << "\n";
    }
    std::cout << "full pooled steps " << steps << " hits including repeats " << winners << "\n";
}

void benchmark(const Exponents &offsets, unsigned width, unsigned count) {
    Exponents ps;
    for (auto it = offsets.rbegin(); it != offsets.rend(); ++it)
        ps.push_back(width - *it);
    Packet group(ps);
    gmp_randclass random(gmp_randinit_mt);
    random.seed(5141 + group.bits);
    constexpr unsigned rounds = 5;
    std::array<std::array<double, rounds>, 3> times;
    for (unsigned r = 0; r < rounds; ++r) {
        Integer seed = random.get_z_range(group.modulus);
        Separate direct(ps, seed);
        Integer folded = seed, division = seed, work;
        for (unsigned arm = 0; arm < 3; ++arm) {
            unsigned mode = (arm + r) % 3;
            auto start = std::clock();
            if (mode == 0) {
                for (unsigned i = 0; i < ps.size(); ++i)
                    for (unsigned j = 0; j < count; ++j) direct.step(i);
            } else if (mode == 1) {
                for (unsigned j = 0; j < count; ++j) group.step(folded);
            } else {
                for (unsigned j = 0; j < count; ++j) {
                    work = division * division - 2;
                    mpz_mod(division.get_mpz_t(), work.get_mpz_t(), group.odd_product.get_mpz_t());
                }
            }
            times[mode][r] = 1e6 * (std::clock() - start) / (CLOCKS_PER_SEC * double(count));
        }
        assert(folded % group.odd_product == division);
        for (unsigned i = 0; i < ps.size(); ++i)
            assert(folded % direct.moduli[i] == direct.states[i]);
    }
    for (auto &arm : times) std::sort(arm.begin(), arm.end());
    double separate = times[0][2], fold = times[1][2], generic = times[2][2];
    std::cout << width << " " << ps.size() << " " << offsets.back() << " "
              << mpz_sizeinbase(group.carry_bound.get_mpz_t(), 2) << " "
              << separate << " " << fold << " " << generic << " "
              << fold / separate << " " << generic / fold << "\n";
}

int main() {
    verify();
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "T k span carry_bits separate_us fold_us division_us fold/separate division/fold\n";
    for (const Exponents &offsets : std::vector<Exponents>{
             {0, 2}, {0, 14}, {0, 4, 6, 10}, {0, 6, 52, 54},
             {0, 2, 24, 30, 32, 38, 42, 48}, {0, 6, 10, 36, 90, 94, 102, 132}}) {
        benchmark(offsets, 8191, 128);
        benchmark(offsets, 65537, 12);
        benchmark(offsets, 262147, 3);
    }
}
