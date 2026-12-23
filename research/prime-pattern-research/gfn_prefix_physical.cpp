// Compare prefix remainders with a zero-run scan of a different integer.
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <ctime>
#include <iostream>
#include <string>
#include <vector>

using Word = unsigned long;
using Wide = __uint128_t;
using Integer = mpz_class;
static_assert(GMP_NUMB_BITS == 64 && sizeof(unsigned long) == 8);

unsigned bits(const Integer& value) {
    return mpz_sizeinbase(value.get_mpz_t(), 2);
}

struct Maximum {
    unsigned exponent = 0;
    unsigned position = 1;
    unsigned inspected = 0;
    unsigned fallback = 0;
};

unsigned valuation(const Integer& value, const Integer& prime) {
    assert(value > 0);
    Integer reduced;
    return mpz_remove(reduced.get_mpz_t(), value.get_mpz_t(), prime.get_mpz_t());
}

Maximum scan(const Integer& h, Word q) {
    const unsigned length = bits(h);
    Word cap = q;
    unsigned depth = 1;
    while (cap <= ((Word(1) << 48) - 1) / q) {
        cap *= q;
        ++depth;
    }
    assert(cap < (Word(1) << 48));
    Word next = q;
    Word remainder = 0;
    Maximum best;
    for (int offset = int((length - 1) / 16) * 16; offset >= 0; offset -= 16) {
        const unsigned width = std::min(16u, length - offset);
        const Word limb = mpz_getlimbn(h.get_mpz_t(), offset / 64);
        const Word block = (limb >> (offset % 64)) & 65535;
        const Word before = remainder;
        remainder = ((before << width) | block) % cap;
        // A divisible prefix inside this block leaves only its suffix modulo next.
        if (remainder % next >= (Word(1) << (width - 1))) continue;
        ++best.inspected;
        Word r = before;
        for (int bit = int(width) - 1; bit >= 0; --bit) {
            r = (2 * r + ((block >> bit) & 1)) % cap;
            const unsigned unread = offset + bit;
            if (unread == 0 || r % next) continue;
            if (!r) {
                ++best.fallback;
                const unsigned actual = valuation(h >> unread, Integer(q));
                assert(actual >= depth);
                if (actual > best.exponent) {
                    best.exponent = actual;
                    best.position = length - unread;
                }
                next = cap;
            } else {
                do {
                    ++best.exponent;
                    next *= q;
                } while (r % next == 0);
                assert(next <= cap);
                best.position = length - unread;
            }
        }
        assert(r == remainder);
    }
    return best;
}

struct Certificate {
    unsigned runs = 0;
    unsigned witness = 0;
};

// Return one hit if present. A hit anywhere in a zero run implies a hit
// immediately after its leading one, since the divisor is odd.
Certificate quotient_check(const Integer& h, const Integer& power) {
    assert(power > 1 && h % power == 0);
    const Integer y = h / power;
    const unsigned width = std::min(64u, bits(power) - 1);
    Word previous = 0;
    Certificate answer;
    for (std::size_t i = 0; i < mpz_size(y.get_mpz_t()); ++i) {
        const Word current = mpz_getlimbn(y.get_mpz_t(), i);
        Wide occupied = (Wide(current) << 64) | previous;
        previous = current;
        for (unsigned covered = 1; covered < width; ) {
            const unsigned delta = std::min(covered, width - covered);
            occupied |= occupied << delta;
            covered += delta;
        }
        // At each set bit test the width less significant bits, across limbs.
        Word starts = current & ~Word((occupied << 1) >> 64);
        while (starts) {
            const unsigned j = 64 * i + __builtin_ctzll(starts);
            starts &= starts - 1;
            if (j <= width) continue;
            ++answer.runs;
            const Integer prefix = h >> j;
            if (prefix % power == 0) {
                answer.witness = j;
                return answer;
            }
        }
    }
    return answer;
}

void control(const Integer& h, Word q) {
    const auto found = scan(h, q);
    Maximum exact;
    const unsigned length = bits(h);
    for (unsigned i = 1; i < length; ++i) {
        const unsigned count = valuation(h >> (length - i), Integer(q));
        if (count > exact.exponent) {
            exact.exponent = count;
            exact.position = i;
        }
    }
    assert(found.exponent == exact.exponent && found.position == exact.position);
    for (Integer power = q; h % power == 0; power *= q) {
        const auto proof = quotient_check(h, power);
        Integer limit;
        mpz_ui_pow_ui(limit.get_mpz_t(), q, exact.exponent);
        assert(bool(proof.witness) == (power <= limit));
    }
}

void controls() {
    unsigned checks = 0;
    for (unsigned h = 3; h <= 16385; h += 2) {
        unsigned part = h;
        for (unsigned q = 3; q <= part; q += 2) {
            if (part % q) continue;
            control(Integer(h), q);
            ++checks;
            do { part /= q; } while (part % q == 0);
        }
    }
    for (Word q : {3, 11, 839}) {
        Integer power;
        mpz_ui_pow_ui(power.get_mpz_t(), q, 40);
        for (unsigned tail : {63, 64, 65, 127, 128, 129, 511, 512, 513}) {
            const Integer h = power * ((Integer(1) << tail) + 1);
            control(h, q);
            if (tail > bits(power)) assert(scan(h, q).fallback);
        }
    }
    std::cout << "Exhaustive pairs " << checks << ", planted 27\n";
}

double elapsed(std::clock_t start) {
    return double(std::clock() - start) / CLOCKS_PER_SEC;
}

int main(int argc, char** argv) {
    assert(argc == 2);
    controls();
    if (std::string(argv[1]) == "controls") return 0;
    assert(std::string(argv[1]) == "physical");
    Word d, level;
    Integer w, head;
    std::cin >> d >> level >> w >> head;
    assert(std::cin && d == 55826137939UL && level == (1UL << 23));
    const auto start = std::clock();
    Integer h;
    mpz_ui_pow_ui(h.get_mpz_t(), d, level);
    assert(mpz_divisible_p(h.get_mpz_t(), w.get_mpz_t()));
    mpz_divexact(h.get_mpz_t(), h.get_mpz_t(), w.get_mpz_t());
    const unsigned length = bits(h);
    assert(length > 3197 && (h >> (length - 3197)) == head);
    std::cout << "H bits " << length << ", W bits " << bits(w)
              << ", generation CPU " << elapsed(start) << '\n';
    for (Word modulus : {1000000007UL, 1000000009UL}) {
        std::cout << "Residue " << modulus << ' ' << h % modulus << '\n';
    }
    const std::vector<Word> primes = {11, 13, 17, 101, 271, 839};
    Word product = 1;
    Integer joint = 1;
    double scan_time = 0, proof_time = 0;
    for (Word q : primes) {
        product *= q;
        const auto before = std::clock();
        const auto found = scan(h, q);
        const auto after = std::clock();
        scan_time += elapsed(before);
        Integer peak;
        mpz_ui_pow_ui(peak.get_mpz_t(), q, found.exponent);
        assert(valuation(h >> (length - found.position), Integer(q)) == found.exponent);
        assert(h % peak == 0);
        const auto proof = quotient_check(h, peak * q);
        assert(!proof.witness);
        Integer threshold = q;
        while (bits(threshold) <= 64) threshold *= q;
        const auto large = quotient_check(h, threshold);
        assert(!large.witness && peak < threshold);
        proof_time += elapsed(after);
        joint *= peak;
        std::cout << "Prime " << q << " exponent " << found.exponent
                  << " first " << found.position << " replayed " << found.inspected
                  << " fallback " << found.fallback << " next runs " << proof.runs
                  << " high runs " << large.runs << '\n';
    }
    assert(product == d);
    std::cout << "LCM " << joint << " bits " << bits(joint)
              << ", remainder CPU " << scan_time << ", certificate CPU " << proof_time << '\n';
}
