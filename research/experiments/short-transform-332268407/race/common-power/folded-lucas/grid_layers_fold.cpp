// Signed two-stage Montgomery reduction for 1 + h*2^m.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <gmpxx.h>
#include <iostream>
#include <vector>

using Integer = mpz_class;
using Bits = mp_bitcnt_t;

static Bits width(const Integer &x) {
    return mpz_sizeinbase(x.get_mpz_t(), 2);
}

class Layer {
    Integer low, square;
    Bits first, second;
    Integer first_factor, second_factor;

    // Truncate towards zero. High and low have the same sign before subtraction.
    void fold(Integer &out, const Integer &value, Bits d, const Integer &factor) {
        mpz_tdiv_r_2exp(low.get_mpz_t(), value.get_mpz_t(), d);
        mpz_tdiv_q_2exp(out.get_mpz_t(), value.get_mpz_t(), d);
        mpz_submul(out.get_mpz_t(), low.get_mpz_t(), factor.get_mpz_t());
    }

public:
    const Integer n;
    const Bits scale;

    Layer(const Integer &h, Bits m, Bits common, bool split)
        : first(split ? common / 2 : m), second(common - first),
          first_factor(h << (m - first)), second_factor(h << (m - second)),
          n((h << m) + 1), scale(common) {
        assert(h > 0 && mpz_odd_p(h.get_mpz_t()));
        assert(first <= m && second <= m && first && second);
        assert(width(n) <= scale && scale <= 2*m);
    }

    Integer encode(const Integer &x) const {
        return (x << scale) % n;
    }

    Integer decode(const Integer &x) {
        Integer middle, result;
        fold(middle, x, first, first_factor);
        fold(result, middle, second, second_factor);
        if (result < 0) result += n;
        return result;
    }

    void step(Integer &x, bool bit) {
        mpz_mul(square.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
        if (bit) mpz_mul_ui(square.get_mpz_t(), square.get_mpz_t(), 3);
        fold(x, square, first, first_factor);
        fold(square, x, second, second_factor);
        x.swap(square);
        // Only the smallest controls may have a radix below 3n.
        if (bit && scale < width(n) + 2 && x >= n) x %= n;
    }

    Integer power(const Integer &exponent) {
        Integer x = encode(3);
        for (Bits i = width(exponent) - 1; i > 0; --i)
            step(x, mpz_tstbit(exponent.get_mpz_t(), i-1));
        return decode(x);
    }
};

static Integer gmp_power(const Integer &base, const Integer &exponent, const Integer &n) {
    Integer result;
    mpz_powm(result.get_mpz_t(), base.get_mpz_t(), exponent.get_mpz_t(), n.get_mpz_t());
    return result;
}

static double milliseconds(std::clock_t start) {
    return 1000.0 * (std::clock() - start) / CLOCKS_PER_SEC;
}

static void controls() {
    size_t steps = 0;
    for (Bits m = 3; m <= 7; ++m) {
        for (unsigned h = 1; h < 1u << m; h += 2) {
            for (bool split : {false, true}) {
                Layer layer(h, m, std::min(2*m, m+width(h)+2), split);
                const long n = layer.n.get_si();
                for (long i = 0; i < n; ++i) {
                    Integer x = layer.encode(i);
                    if (x != 0 && i%2) x -= n;
                    for (bool bit : {false, true}) {
                        Integer y = x;
                        layer.step(y, bit);
                        assert(-n < y && y < n);
                        assert(layer.decode(y) == ((bit ? 3 : 1)*i*i) % n);
                        ++steps;
                    }
                }
            }
        }
    }
    std::cout << "Signed boundary steps " << steps << std::endl;
}

static void benchmark(const Integer &h, Bits m, Bits scale, Bits chain, int repeats) {
    Layer end_split(h, m, scale, false);
    Layer half_split(h, m, scale, true);
    const Integer &n = end_split.n;
    // The short runs use actual leading bits of the exponent, then a pure squaring tail.
    Integer exponent = (n - 1) >> 1;
    Integer start = 3;
    if (chain) {
        Bits prefix = width(width(n)) + 2;
        start = gmp_power(3, exponent >> (width(exponent)-prefix), n);
        exponent = Integer(1) << chain;
    }
    Integer golden = gmp_power(start, exponent, n);
    std::array<std::vector<double>, 3> times;
    for (int r = 0; r < repeats; ++r) {
        for (int order = 0; order < 3; ++order) {
            int k = (order + r) % 3;
            auto began = std::clock();
            Integer answer;
            if (k == 0) {
                answer = gmp_power(start, exponent, n);
            } else {
                Layer &layer = k == 1 ? end_split : half_split;
                if (chain) {
                    Integer x = layer.encode(start);
                    for (Bits i = 0; i < chain; ++i) layer.step(x, false);
                    answer = layer.decode(x);
                } else {
                    answer = layer.power(exponent);
                }
            }
            times[k].push_back(milliseconds(began));
            assert(answer == golden);
        }
    }
    std::cout << "Bits, chain (0=full), prime return, ms " << width(n)
              << ' ' << chain << ' ' << (golden == n-1);
    for (auto &samples : times) {
        std::sort(samples.begin(), samples.end());
        std::cout << ' ' << samples[repeats/2];
    }
    std::cout << std::endl;
}

static void full_step(const Integer &h, Bits m, Bits scale) {
    Layer layer(h, m, scale, true);
    const Integer &n = layer.n;
    Bits b = width(h);
    Integer prefix = h >> (b-29);
    bool bit = mpz_tstbit(h.get_mpz_t(), b-30);
    // This prefix has at most twice as many bits as n before reduction.
    // Form it directly to avoid a full-width Montgomery setup for every bit.
    Integer natural;
    mpz_ui_pow_ui(natural.get_mpz_t(), 3, prefix.get_ui());
    natural %= n;
    Integer encoded = layer.encode(natural);
    std::cout << "Full layer, n bits, prefix, next bit, natural and scaled widths "
              << width(n) << ' ' << prefix << ' ' << bit << ' '
              << width(natural) << ' ' << width(encoded) << std::endl;
    auto began = std::clock();
    layer.step(encoded, bit);
    double folded = milliseconds(began);
    assert(-n < encoded && encoded < n);
    began = std::clock();
    Integer direct = natural * natural;
    if (bit) direct *= 3;
    direct %= n;
    double normal = milliseconds(began);
    Integer actual = layer.decode(encoded);
    assert(actual == direct);
    std::cout << "Direct square and remainder, folded ms " << normal << ' ' << folded
              << " result bits and mod 1000000007 " << width(actual) << ' '
              << actual % 1000000007 << std::endl;
}

int main() {
    std::string mode;
    while (std::cin >> mode) {
        if (mode == "controls") {
            controls();
            continue;
        }
        if (mode == "small") {
            unsigned long h, m;
            size_t count = 0, positive = 0;
            while (std::cin >> h >> m && h) {
                for (bool split : {false, true}) {
                    Layer layer(h, m, std::min(2*m, m+width(h)+2), split);
                    auto answer = layer.power((layer.n-1) >> 1);
                    assert(answer == gmp_power(3, (layer.n-1) >> 1, layer.n));
                    if (!split && answer == layer.n-1) ++positive;
                }
                ++count;
            }
            std::cout << "Grid " << count << ' ' << positive << std::endl;
            continue;
        }
        Bits m, scale, chain;
        int repeats;
        size_t bytes;
        std::cin >> m >> scale >> chain >> repeats >> bytes;
        assert(m > 0 && m < scale && scale <= 2*m && bytes <= 20000000);
        if (std::cin.get() != '\n') return 1;
        Integer h;
        {
            std::vector<unsigned char> data(bytes);
            std::cin.read(reinterpret_cast<char *>(data.data()), bytes);
            assert(std::cin.good());
            mpz_import(h.get_mpz_t(), bytes, -1, 1, 0, 0, data.data());
        }
        if (mode == "one") {
            full_step(h, m, scale);
        } else {
            assert(mode == "bench" && repeats > 0 && repeats % 2 && (chain || m < 20000));
            benchmark(h, m, scale, chain, repeats);
        }
    }
}
