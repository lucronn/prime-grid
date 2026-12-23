// Exact low words of two common base-three squaring checkpoints on a Proth grid.
#include <gmpxx.h>
#include <sys/resource.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <vector>

using Word = unsigned long;
static_assert(sizeof(Word) == 8);

static double now() {
    return double(std::clock()) / CLOCKS_PER_SEC;
}

static Word row(Word i) { return 1 + 6*i; }
static Word col(Word j) { return 1 + 6*((1UL << 26) + j); }

static Word word(const mpz_class& n) {
    assert(n >= 0);
    return n.get_ui();
}

struct Checkpoint {
    Word tail;
    mpz_class first, second;
};

// Certify separation of the fractional part of T/W^2 from rationals
// having denominators up to the product of all row and column factors.
static void separation(const mpz_class& t, Word m, const mpz_class& product) {
    constexpr Word precision = 100000;
    mpz_class scale = mpz_class(1) << precision;
    mpz_class head = (t >> (2*m-precision)) % scale;
    mpz_class previous = scale, remainder = head, prev_den = 0, den = 1;
    while (abs(den) <= 4*product) {
        assert(remainder != 0);
        mpz_class quotient = previous/remainder;
        previous -= quotient*remainder;
        prev_den -= quotient*den;
        previous.swap(remainder);
        prev_den.swap(den);
    }
    assert(gcd(den, prev_den) == 1);
    assert((remainder+abs(den))*2*product <= scale);
    assert(abs(den) < (mpz_class(1) << 40680));
    std::cout << "convergent denominator bits=" << mpz_sizeinbase(den.get_mpz_t(), 2)
              << " residual bits=" << mpz_sizeinbase(remainder.get_mpz_t(), 2) << std::endl;
}

static Checkpoint compress(const mpz_class& t, Word m, const mpz_class& product, int degree) {
    // A positive leading fraction of the bottom digit puts F/n in (0,1/(h-1)).
    assert(mpz_sizeinbase(t.get_mpz_t(), 2) <= (degree+1)*m);
    mpz_class a = t >> (m-24);
    assert((word(a) & 0xffffff) != 0);
    if (m == 332192810 && degree == 1) {
        const Word head = word(a) & 0xffffff;
        assert(head >= 256 && head < (1UL << 24)-256);
        assert(head < (1UL << 23)-256 || head >= (1UL << 23)+256);
        std::cout << "bottom limb high 24 bits=" << head << std::endl;
    }
    a >>= 24;
    Checkpoint out{word(t), a % (product << 64), 0};
    if (degree == 2) {
        a >>= m;
        out.second = a % ((product*product) << 64);
    }
    return out;
}

struct TwoWords {
    Word a, b;
};

static Word reference(const mpz_class& t, Word h, Word m) {
    mpz_class modulus = (mpz_class(h) << m)+1;
    mpz_class residue = t % modulus;
    return word(residue);
}

static void run(Word m, Word s, Word side, Word tile, bool verify_all, bool full_checks = true) {
    const double start = now();
    assert(m % 2 == 0 && m > 64 && side <= 1024 && side % tile == 0);
    assert(row(side-1)*col(side-1) < (1UL << 42));
    std::vector<mpz_class> horizontal(side/tile, 1), vertical(side/tile, 1);
    mpz_class product = 1;
    for (Word i = 0; i < side; ++i) {
        horizontal[i/tile] *= row(i);
        vertical[i/tile] *= col(i);
        product *= row(i)*col(i);
    }
    mpz_class t;
    mpz_ui_pow_ui(t.get_mpz_t(), 3, 1UL << s);
    assert(mpz_sizeinbase(t.get_mpz_t(), 2) > m);
    auto one = compress(t, m, product, 1);
    const double first_time = now();
    // Save just the first checkpoint's direct comparison at three positions.
    const std::vector<Word> sample{0, side*side/3, side*side-1};
    std::vector<Word> direct;
    std::vector<mpz_class> correction1, correction2;
    if (verify_all) {
        correction1.resize(side*side);
        correction2.resize(side*side);
    }
    if (!verify_all && full_checks) {
        for (Word i : sample) direct.push_back(reference(t, row(i/side)*col(i%side), m));
    }
    const double first_verified = now();
    t *= t;
    assert(mpz_sizeinbase(t.get_mpz_t(), 2) > 2*m);
    auto two = compress(t, m, product, 2);
    const double second_time = now();
    if (!verify_all) {
        if (full_checks) {
            for (Word i : sample) direct.push_back(reference(t, row(i/side)*col(i%side), m));
        }
        separation(t, m, product);
        mpz_class().swap(t);
    }
    const double second_verified = now();
    std::vector<TwoWords> out(side*side);
    mpz_class q, rem, square, numerator;
    for (Word i = 0; i < side; i += tile) {
        for (Word j = 0; j < side; j += tile) {
            const mpz_class block = horizontal[i/tile]*vertical[j/tile];
            const mpz_class den1 = block << 64;
            const mpz_class den2 = den1*block;
            const mpz_class a = one.first % den1;
            const mpz_class b = two.first % den1;
            const mpz_class c = two.second % den2;
            for (Word x = i; x < i+tile; ++x) {
                for (Word y = j; y < j+tile; ++y) {
                    const Word h = row(x)*col(y);
                    Word z1 = mpz_fdiv_q_ui(q.get_mpz_t(), a.get_mpz_t(), h);
                    Word low1 = one.tail-word(q);
                    square = mpz_class(h)*h;
                    numerator = b*h-c;
                    mpz_fdiv_qr(q.get_mpz_t(), rem.get_mpz_t(), numerator.get_mpz_t(), square.get_mpz_t());
                    // Refuse to count a word unless the omitted fraction cannot carry.
                    assert(rem <= square-h-2);
                    if (verify_all) {
                        correction1[x*side+y] = z1;
                        correction2[x*side+y] = rem;
                    }
                    mpz_fdiv_r_2exp(q.get_mpz_t(), q.get_mpz_t(), 64);
                    out[x*side+y] = {low1, two.tail-word(q)};
                }
            }
        }
    }
    const double decoded = now();
    if (verify_all) {
        mpz_class prev;
        mpz_ui_pow_ui(prev.get_mpz_t(), 3, 1UL << s);
        for (Word i = 0; i < side*side; ++i) {
            Word h = row(i/side)*col(i%side);
            mpz_class n = (mpz_class(h) << m)+1;
            mpz_class x = prev % n;
            mpz_class y = (x*x) % n;
            assert(word(x) == out[i].a && word(y) == out[i].b);
        }
    } else if (full_checks) {
        for (Word j = 0; j < sample.size(); ++j) {
            assert(direct[j] == out[sample[j]].a);
            assert(direct[j+sample.size()] == out[sample[j]].b);
        }
    }
    const double finished = now();
    if (verify_all) {
        const mpz_class w = mpz_class(1) << m;
        const mpz_class t0 = t % w, t1 = (t >> m) % w, t2 = t >> (2*m);
        mpz_class prev;
        mpz_ui_pow_ui(prev.get_mpz_t(), 3, 1UL << s);
        const mpz_class b0 = prev % w, b1 = prev >> m;
        for (Word i = 0; i < side*side; ++i) {
            const Word h = row(i/side)*col(i%side);
            mpz_class n = w*h+1;
            assert(b0*h-b1+n*correction1[i] == (prev%n)*h);
            assert((t0*h-t1)*h+t2+n*correction2[i] == (t%n)*h*h);
        }
    }
    Word hash1 = 0, hash2 = 0;
    for (auto [a, b] : out) {
        hash1 = hash1*0x9e3779b185ebca87UL + a;
        hash2 = hash2*0x9e3779b185ebca87UL + b;
    }
    if (m == 332192810) {
        assert(hash1 == 0x73d9d9f801a1da8dUL && hash2 == 0x7f62a0f77314581dUL);
    }
    const double shared = first_time-start + second_time-first_verified;
    const double checks = first_verified-first_time + second_verified-second_time + finished-decoded;
    std::cout << "m=" << m << " s=" << s << " count=" << side*side
              << " tile=" << tile << " product_bits=" << mpz_sizeinbase(product.get_mpz_t(),2)
              << " shared_s=" << shared << " decode_s=" << decoded-second_verified
              << " checked=" << (verify_all ? side*side : direct.size()/2) << " checks_s=" << checks
              << " hashes=" << std::hex << hash1 << " " << hash2 << std::dec << std::endl;
    for (Word i : sample) {
        std::cout << "sample " << i << " " << std::hex << out[i].a << " " << out[i].b
                  << std::dec << std::endl;
    }
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    std::cout << "maxrss=" << usage.ru_maxrss << std::endl;
}

int main(int argc, char** argv) {
    std::cout << std::fixed << std::setprecision(6);
    if (argc == 2) {
        std::string option(argv[1]);
        assert(option == "--prize" || option == "--prize-direct");
        run(332192810, 28, 1024, 8, false, option == "--prize-direct");
        return 0;
    }
    assert(argc == 1);
    run(634, 9, 256, 8, true);
    run(10138, 13, 128, 8, true);
    run(162204, 17, 32, 8, true);
}
