// Complete scaled tests, including setup and conversion from natural residues.
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <gmpxx.h>
#include <iostream>
#include <vector>

using Integer = mpz_class;
using Bits = mp_bitcnt_t;

static Bits width(const Integer &value) {
    return mpz_sizeinbase(value.get_mpz_t(), 2);
}

struct Position {
    unsigned long a;
    Bits t;
    Integer n;
};

static Integer direct(const Position &pos) {
    Integer answer, exponent = (pos.n-1) >> 1;
    mpz_powm(answer.get_mpz_t(), Integer(3).get_mpz_t(), exponent.get_mpz_t(),
             pos.n.get_mpz_t());
    return answer;
}

struct Prefix {
    Bits bits = 1;
    std::vector<Integer> digits{3};

    // Pick the longest binary prefix whose unreduced power fits four digits.
    void prepare(const Integer &y) {
        Integer power = 3;
        while (true) {
            const bool bit = mpz_tstbit(y.get_mpz_t(), width(y)-bits-1);
            Integer next = power * power;
            if (bit) next *= 3;
            if (width(next) > 4*(width(y)-1)) break;
            power.swap(next);
            ++bits;
        }
        digits.clear();
        while (power != 0) {
            Integer quotient, digit;
            mpz_tdiv_qr(quotient.get_mpz_t(), digit.get_mpz_t(),
                        power.get_mpz_t(), y.get_mpz_t());
            digits.push_back(std::move(digit));
            power.swap(quotient);
        }
        assert(digits.size() >= 2 && digits.size() <= 4);
    }

    Integer encode(const Position &pos, Bits shift) const {
        // Y = -a/4^t (mod n). Incorporate the inverse of the common
        // denominator into the B_t^2 / a^2 encoding.
        Integer value = digits.back();
        Bits scale = 0;
        for (size_t i = digits.size()-1; i > 0; --i) {
            scale += 2*pos.t;
            value = (digits[i-1] << scale) - pos.a*value;
        }
        assert(2*shift >= scale);
        Integer denominator = Integer(pos.a)*pos.a, inverse;
        const auto ok = mpz_invert(inverse.get_mpz_t(), denominator.get_mpz_t(),
                                   pos.n.get_mpz_t());
        assert(ok);
        return ((value << (2*shift-scale))*inverse) % pos.n;
    }
};

class CommonPower {
    const Integer &factor;
    const unsigned long a;
    const Bits shift;
    Integer low, scratch;

    void fold(Integer &out, const Integer &in) {
        mpz_tdiv_r_2exp(low.get_mpz_t(), in.get_mpz_t(), shift);
        mpz_tdiv_q_2exp(out.get_mpz_t(), in.get_mpz_t(), shift);
        out *= a;
        mpz_submul(out.get_mpz_t(), factor.get_mpz_t(), low.get_mpz_t());
    }

public:
    CommonPower(const Integer &c, unsigned long label, Bits d)
        : factor(c), a(label), shift(d) {}

    Integer power(const Position &pos, const Integer &y, const Prefix &prefix) {
        Integer x = prefix.encode(pos, shift);
        // Append the unprocessed bits of Y/2, then the 2t additional zeros.
        const Bits count = width(y)-1-prefix.bits;
        for (Bits i = count + 2*pos.t; i; --i) {
            mpz_mul(scratch.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
            if (i > 2*pos.t && mpz_tstbit(y.get_mpz_t(), i-2*pos.t)) scratch *= 3;
            fold(x, scratch);
            fold(scratch, x);
            x.swap(scratch);
        }
        fold(scratch, x);
        fold(x, scratch);
        mpz_mod(x.get_mpz_t(), x.get_mpz_t(), pos.n.get_mpz_t());
        return x;
    }
};

int main() {
    Integer h;
    Bits m, d;
    int repeats;
    while (std::cin >> h >> m >> d >> repeats) {
        const Integer y = h << m;
        const Integer factor = y >> d;
        std::vector<Position> positions;
        for (unsigned long a : {5, 11, 17, 23}) {
            assert(h % (a*a) == 0 && 3*a*a*y < (Integer(1) << (2*d)));
            for (Bits t : {0, 31})
                positions.push_back({a, t, 1+((y/a) << (2*t))});
        }
        std::array<std::vector<double>, 3> times;
        std::vector<Integer> expected;
        for (auto &pos : positions) expected.push_back(direct(pos));
        Bits prefix_bits = 0;
        for (int round = 0; round < repeats; ++round) {
            for (int order = 0; order < 3; ++order) {
                const int method = (order+round) % 3;
                std::vector<Integer> answers;
                const auto began = std::clock();
                Prefix prefix;
                if (method == 2) {
                    prefix.prepare(y);
                    prefix_bits = prefix.bits;
                }
                for (auto &pos : positions) {
                    if (method == 0) {
                        answers.push_back(direct(pos));
                    } else {
                        CommonPower common(factor, pos.a, d+2*pos.t);
                        answers.push_back(common.power(pos, y, prefix));
                    }
                }
                times[method].push_back(1000.0*(std::clock()-began)/CLOCKS_PER_SEC);
                for (size_t i = 0; i < positions.size(); ++i) {
                    const auto &pos = positions[i];
                    Integer ref;
                    mpz_powm_ui(ref.get_mpz_t(), expected[i].get_mpz_t(),
                                method ? pos.a : 1, pos.n.get_mpz_t());
                    assert(answers[i] == ref);
                    assert((answers[i] == pos.n-1) == (expected[i] == pos.n-1));
                }
            }
        }
        std::cout << width(y) << " " << prefix_bits;
        for (auto &v : times) {
            std::sort(v.begin(), v.end());
            std::cout << " " << v[repeats/2];
        }
        std::cout << std::endl;
    }
}
