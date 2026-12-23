/* Replay a base-3 P-1 stage on Fermat moduli, or count the F29 operations.
 * Each archived base is 3^(2^(j*stride)) mod F. Only small cases do a stage.
 */
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = mpz_class;
using Clock = std::chrono::steady_clock;
constexpr unsigned window = 5;
constexpr unsigned entries = 1U << (window - 1);

static void check(bool ok, const char *why) {
    if (!ok) throw std::runtime_error(why);
}

// lcm(1..B) has one copy of p for each integer k >= 1 with p^k <= B.
static Integer exponent(unsigned n, unsigned bound) {
    Integer result = 1, part;
    for (unsigned k = 1; (1UL << k) <= bound; ++k) {
        mpz_root(part.get_mpz_t(), Integer(bound).get_mpz_t(), k);
        mpz_primorial_ui(part.get_mpz_t(), part.get_ui());
        result *= part;
    }
    return result << (n + 1);
}

static unsigned bits(const Integer &x) {
    return mpz_sizeinbase(x.get_mpz_t(), 2);
}

// Read disjoint odd windows starting at the low end of a chunk. For F29
// only count them, so the large power tables never have to be allocated.
static unsigned windows(const Integer &e, unsigned start, unsigned length,
                        unsigned width, std::vector<unsigned char> *digits = nullptr) {
    const unsigned end = std::min(start + length, bits(e));
    unsigned count = 0;
    for (auto i = mpz_scan1(e.get_mpz_t(), start); i < end;
         i = mpz_scan1(e.get_mpz_t(), i + width)) {
        ++count;
        if (digits) {
            unsigned value = 0;
            for (unsigned j = 0; j < width && i+j < end; ++j)
                value |= mpz_tstbit(e.get_mpz_t(), i+j) << j;
            digits->at(i-start) = value;
        }
    }
    return count;
}

struct Fermat {
    const unsigned size;
    const Integer modulus;
    Integer product, high;

    explicit Fermat(unsigned n) : size(1U << n), modulus((Integer(1) << size) + 1) {}

    // For canonical x,y, x*y <= 2^(2*size), so one signed correction suffices.
    void multiply(Integer &x, const Integer &y) {
        mpz_mul(product.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
        mpz_fdiv_r_2exp(x.get_mpz_t(), product.get_mpz_t(), size);
        mpz_fdiv_q_2exp(high.get_mpz_t(), product.get_mpz_t(), size);
        x -= high;
        if (x < 0) x += modulus;
    }

    void triple(Integer &x) const {
        x *= 3;
        if (x >= modulus) x -= modulus;
        if (x >= modulus) x -= modulus;
    }

    Integer direct(const Integer &e) {
        Integer x = 3;
        for (int i = bits(e)-2; i >= 0; --i) {
            multiply(x, x);
            if (mpz_tstbit(e.get_mpz_t(), i)) triple(x);
        }
        return x;
    }

    Integer reuse(const Integer &e, unsigned stride, const std::vector<Integer> &archive) {
        check(bits(e) <= stride * (archive.size()+1), "exponent too long");
        std::vector<std::vector<Integer>> odd;
        std::vector<std::vector<unsigned char>> digits;
        for (const Integer &base : archive) {
            odd.emplace_back(entries);
            auto &row = odd.back();
            row[0] = base;
            Integer square = base;
            multiply(square, square);
            for (unsigned i = 1; i < entries; ++i) {
                row[i] = row[i-1];
                multiply(row[i], square);
            }
            digits.emplace_back(stride, 0);
            windows(e, stride * odd.size(), stride, window, &digits.back());
        }
        Integer x = 1;
        for (int i = stride-1; i >= 0; --i) {
            multiply(x, x);
            if (mpz_tstbit(e.get_mpz_t(), i)) triple(x);
            for (unsigned j = 0; j < archive.size(); ++j) {
                unsigned value = digits[j][i];
                if (value) multiply(x, odd[j][value/2]);
            }
        }
        return x;
    }
};

static Integer read_value(unsigned bytes) {
    std::vector<char> raw(bytes);
    check(bool(std::cin.read(raw.data(), bytes)), "short proof word");
    Integer value;
    mpz_import(value.get_mpz_t(), bytes, -1, 1, 0, 0, raw.data());
    return value;
}

// Test the odd order divisors of 2^(2^n-cut)-1 using an archived endpoint.
// A Bezout coefficient makes the result cheap to check without another GCD.
static void difference(unsigned n, unsigned cut, bool replay) {
    Fermat f(n);
    const unsigned width = f.size/8;
    const Integer end = read_value(width);
    check(end > 0 && end < f.modulus && cut < f.size, "bad difference input");
    Integer short_power = 3;
    const auto start = Clock::now();
    for (unsigned i = 0; i < cut; ++i)
        f.multiply(short_power, short_power);
    Integer delta = end-short_power;
    if (delta < 0) delta += f.modulus;
    check(delta != 0, "degenerate difference");
    const auto ready = Clock::now();
    Integer factor, coefficient;
    if (replay) {
        coefficient = read_value(width+1);
        factor = read_value(width+1);
    } else {
        mpz_gcdext(factor.get_mpz_t(), coefficient.get_mpz_t(), nullptr,
                   delta.get_mpz_t(), f.modulus.get_mpz_t());
        if (coefficient < 0) coefficient += f.modulus;
    }
    const auto computed = Clock::now();
    check(factor > 0 && factor < f.modulus && coefficient >= 0 && coefficient < f.modulus,
          "noncanonical certificate");
    check(mpz_divisible_p(f.modulus.get_mpz_t(), factor.get_mpz_t()) &&
          mpz_divisible_p(delta.get_mpz_t(), factor.get_mpz_t()), "not a divisor");
    Integer residue = coefficient;
    f.multiply(residue, delta);
    check(residue == factor, "bad Bezout coefficient");
    check(std::cin.peek() == EOF, "extra input for difference");
    std::cerr << n << " " << cut << " " << end.get_ui() << " " << short_power.get_ui()
              << " " << bits(short_power) << " " << bits(factor) << " "
              << std::chrono::duration<double>(ready-start).count() << " "
              << std::chrono::duration<double>(computed-ready).count() << " "
              << std::chrono::duration<double>(Clock::now()-computed).count() << std::endl;
    if (!replay) {
        for (const Integer *value : {&coefficient, &factor}) {
            std::vector<char> buf(width+1);
            mpz_export(buf.data(), nullptr, -1, 1, 0, 0, value->get_mpz_t());
            std::cout.write(buf.data(), buf.size());
        }
        check(bool(std::cout), "failed to write difference certificate");
    }
}

static void benchmark(unsigned n, unsigned bound) {
    Fermat f(n);
    const auto mid = read_value(f.size/8);
    const auto end = read_value(f.size/8);
    const Integer e = exponent(n, bound);
    const unsigned stride = f.size/2;
    check(bits(e) > f.size, "highest chunk unused");
    Integer replay = 3;
    for (unsigned j = 1; j <= f.size; ++j) {
        f.multiply(replay, replay);
        if (j == stride) check(replay == mid, "proof midpoint mismatch");
    }
    check(replay == end, "proof endpoint mismatch");

    const std::vector<Integer> bases{mid, end};
    Integer reference;
    for (unsigned pass = 0; pass < 4; ++pass) {
        const bool reuse = pass == 1 || pass == 2;
        auto start = Clock::now();
        Integer x = reuse ? f.reuse(e, stride, bases) : f.direct(e);
        double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
        if (pass == 0) reference = x;
        check(x == reference, "different powers");
        Integer factor = gcd(x-1, f.modulus);
        std::cout << "stage " << n << " " << bound << " " << bits(e) << " "
                  << (reuse ? "archive" : "direct") << " " << elapsed << " "
                  << x.get_ui() << " " << factor << std::endl;
    }
    // General GMP powering is independent of the Fermat reduction above.
    Integer independent = 3;
    mpz_powm(independent.get_mpz_t(), independent.get_mpz_t(), e.get_mpz_t(),
             f.modulus.get_mpz_t());
    check(reference == independent, "GMP power mismatch");
}

static void plan() {
    constexpr unsigned bound = 460000000;
    constexpr unsigned size = 1U << 29;
    const Integer e = exponent(29, bound);
    check(bits(e) > size && bits(e) <= size*5/4, "unexpected F29 exponent length");
    constexpr unsigned long q = 2405286912458753UL;
    check(mpz_divisible_ui_p(e.get_mpz_t(), q-1), "known factor not covered");
    for (unsigned count : {1U, 2U, 4U}) {
        const unsigned stride = size / count;
        const unsigned long tables = count * entries;
        unsigned products = tables - count;
        for (unsigned j = 1; j <= count; ++j)
            products += windows(e, stride*j, stride, window);
        std::cout << "plan " << bound << " " << bits(e) << " " << count << " "
                  << stride + count << " " << products << " " << tables * (size/8)
                  << std::endl;
    }
}

int main(int argc, char **argv) try {
    if (argc == 2 && std::string(argv[1]) == "plan") {
        plan();
    } else if (argc == 4 && (std::string(argv[1]) == "difference" ||
                            std::string(argv[1]) == "replay")) {
        const auto n = std::stoul(argv[2]), cut = std::stoul(argv[3]);
        check((n == 12 || n == 14 || n == 16 || n == 29) && cut <= 128, "bad case");
        difference(n, cut, std::string(argv[1]) == "replay");
    } else {
        check(argc == 1, "expected no option, plan, difference n cut or replay n cut");
        benchmark(12, 4000);
        benchmark(14, 16000);
        benchmark(16, 62000);
        check(std::cin.peek() == EOF, "extra proof data");
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
