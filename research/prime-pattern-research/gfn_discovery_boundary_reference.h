// Host fixture for the complete checked parity boundary. All expected images
// come from signed GMP digits, independently of the device conversion tables.
#pragma once

#include <cstdint>
#include "gfn_discovery_boundary_tables.h"

#if defined(__CUDA_ARCH__)
namespace boundary::reference {
class Oracle {
public:
    explicit Oracle(const Plan&);
    void seed(unsigned*, std::uint8_t*, int) const;
    void check(const unsigned*, const std::uint8_t*, const unsigned*, const int*,
               const unsigned*, const std::uint8_t*, const unsigned*, const std::uint8_t*,
               const std::uint16_t*, int) const;
};
}
#else
#include <array>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>

namespace boundary::reference {
class Oracle {
    using Big = mpz_class;
    static constexpr int period = 4096;
    static_assert(sizeof(unsigned)==4 && sizeof(long)==8);

    struct Image {
        unsigned words[11];
        std::uint8_t bit;
    };

    struct Row {
        int carry, threshold;
        unsigned wide[12];
        Image original, cold, fresh[3][3];

        int outgoing(std::uint16_t random) const {
            const int draw = (random & 65528u) | 4u;
            if (draw < threshold) return -1;
            return draw >= threshold + 65536 ? 1 : 0;
        }
    };

    Plan plan;
    Big core = 1, radix;
    std::array<Big,5> part, inverse;
    std::vector<Row> bank;
    Row head;

    static void require(bool valid, const char* message) {
        if (!valid) throw std::runtime_error(message);
    }

    static long centered(long value, long modulus) {
        long r = value % modulus;
        if (r < 0) r += modulus;
        return 2*r >= modulus ? r-modulus : r;
    }

    Image encode(const Big& digit) const {
        Image result;
        for (int j=0; j<11; ++j) {
            const Big scaled = digit * plan.scales[j];
            result.words[j] = unsigned(mpz_fdiv_ui(scaled.get_mpz_t(),plan.fields[j]));
        }
        result.bit = std::uint8_t(mpz_odd_p(digit.get_mpz_t()));
        return result;
    }

    // Divide the known digit minus its five centered terms by S exactly.
    // The device instead has to infer this quotient from its sixth field.
    int export_carry(const Big& digit) const {
        Big rest = digit;
        Big sum = 1L << 28;
        for (int j=0; j<5; ++j) {
            const Big product = digit * inverse[j];
            const long t = centered(mpz_fdiv_ui(product.get_mpz_t(),plan.fields[j]),plan.fields[j]);
            rest -= t * part[j];
            sum += (Big(t) >> 1);
        }
        require(rest % core == 0,"nonintegral export lift");
        const Big c = rest/core + (sum >> 29);
        require(abs(c) <= plan.d,"unexpected export carry");
        return int(c.get_si());
    }

    Row make_row(const Big& digit, int incoming, bool last) const {
        Row row;
        row.original = encode(digit);
        row.carry = export_carry(digit);
        const Big x = plan.d*digit - radix*row.carry + incoming;
        require(abs(x) < radix,"ordinary digit out of range");
        for (int j=0; j<12; ++j)
            row.wide[j] = unsigned(mpz_fdiv_ui(x.get_mpz_t(),plan.ordinary[j]));

        const long v = centered(mpz_fdiv_ui(x.get_mpz_t(),plan.d),plan.d);
        // The next low residue depends only on this carry. At the seam,
        // negate after centering the head's signed incoming correction.
        const long next = last ? -centered(-row.carry,plan.d) : centered(row.carry,plan.d);
        const Big restored = (x-v)/plan.d + core*next;
        require(abs(restored) < radix && (x-v)%plan.d == 0,"invalid cold digit");
        row.cold = encode(restored);

        // h = floor(e/C + draw/65536) changes at ceil(-65536 e/C)
        // and one period later. Compute both comparisons without floats.
        const Big numerator = -(digit << 16);
        Big cutoff;
        mpz_cdiv_q(cutoff.get_mpz_t(),numerator.get_mpz_t(),radix.get_mpz_t());
        row.threshold = int(cutoff.get_si());
        for (int h=-1; h<=1; ++h)
            for (int prior=-1; prior<=1; ++prior)
                row.fresh[h+1][prior+1] = encode(digit - h*radix + prior);
        return row;
    }

    unsigned seed_word(const Image& image, int j) const {
        return unsigned(centered(image.words[j],plan.fields[j]));
    }

    static bool matches(unsigned word, unsigned expected, unsigned q) {
        // Accept either signed representative in (-q,q), with zero unique.
        return word == expected || (expected != 0 && word == expected-q);
    }

public:
    explicit Oracle(const Plan& p) : plan(p) {
        require(plan.d == 484 || plan.d == 538,"unknown parity plan");
        for (int j=0; j<11; ++j)
            require(plan.fields[j] > 1 && plan.scales[j] > 0 &&
                    plan.scales[j] < plan.fields[j],"invalid compact field");
        for (int q : plan.ordinary) require(q > 1,"invalid ordinary field");
        for (int j=0; j<5; ++j) core *= plan.fields[j];
        radix = core * plan.d;
        for (int j=0; j<5; ++j) {
            const Big q = plan.fields[j];
            part[j] = core / q;
            require(mpz_invert(inverse[j].get_mpz_t(),part[j].get_mpz_t(),q.get_mpz_t()),
                    "invalid compact basis");
        }

        std::vector<Big> digits = {0,1,-1,radix,-radix,radix-1,1-radix,radix/2,-radix/2,core};
        for (int draw : {4,32764,32772,65532}) {
            const Big edge = -(radix*draw/65536);
            for (int delta=-1; delta<=1; ++delta) digits.push_back(edge+delta);
        }
        for (int k : {1,plan.d/2-1,plan.d/2+1,plan.d-1}) {
            digits.push_back(k*core);
            digits.push_back(-k*core);
        }
        gmp_randclass rng(gmp_randinit_mt);
        rng.seed(20261221540UL);
        while (digits.size() < period-1) digits.push_back(rng.get_z_range(2*radix+1)-radix);
        digits.push_back(radix/2);
        bank.reserve(period);
        int prior = plan.d/2;
        for (const auto& digit : digits) {
            bank.push_back(make_row(digit,prior,false));
            prior = bank.back().carry;
        }
        require(prior == plan.d/2,"missing half-modulus seam");
        head = make_row(digits.front(),-prior,false);
    }

    void seed(unsigned* compact, std::uint8_t* bits, int n) const {
        require(compact && bits && n >= 32 && n <= (1<<21),"invalid boundary seed");
        for (int i=0; i<n; ++i) {
            const Image& source = (i == n-1 ? bank.back() : bank[i%period]).original;
            bits[i] = source.bit;
            for (int j=0; j<11; ++j) compact[j*n+i] = seed_word(source,j);
        }
    }

    void check(const unsigned* compact, const std::uint8_t* bits,
               const unsigned* wide, const int* carry,
               const unsigned* cold, const std::uint8_t* coldBits,
               const unsigned* fresh, const std::uint8_t* freshBits,
               const std::uint16_t* random, int n) const {
        require(compact && bits && wide && carry && cold && coldBits && fresh && freshBits &&
                random && n >= 32 && n <= (1<<21),"invalid boundary images");
        const Row tail = make_row(radix/2,bank[(n-2)%period].carry,true);
        int prior = -tail.outgoing(random[n-1]);
        for (int i=0; i<n; ++i) {
            const Row& row = i == 0 ? head : (i == n-1 ? tail : bank[i%period]);
            const int h = row.outgoing(random[i]);
            const Image& redraw = row.fresh[h+1][prior+1];
            require(carry[i] == row.carry,"incorrect export carry");
            require(bits[i] == row.original.bit && coldBits[i] == row.cold.bit &&
                    freshBits[i] == redraw.bit,"incorrect parity bit");
            for (int j=0; j<12; ++j)
                require(wide[j*n+i] == row.wide[j],"incorrect ordinary word");
            for (int j=0; j<11; ++j) {
                const int pos = j*n+i;
                require(compact[pos] == seed_word(row.original,j),"changed compact word");
                require(matches(cold[pos],row.cold.words[j],plan.fields[j]),"incorrect cold word");
                require(matches(fresh[pos],redraw.words[j],plan.fields[j]),"incorrect fresh word");
            }
            prior = h;
        }
    }
};
} // namespace boundary::reference
#endif
