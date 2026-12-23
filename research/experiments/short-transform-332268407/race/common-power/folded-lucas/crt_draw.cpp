// Generate a centered-root challenge on many k*2^m-1 moduli from one square.
// Only the final canonical square and modulus belong at the predictor boundary.
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Big = mpz_class;
using Word = mp_limb_t;
using Clock = std::chrono::steady_clock;
static_assert(GMP_NUMB_BITS == 64 && sizeof(unsigned long) == 8);

static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

static void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Reference reduction. If x = H*2^m+L, divmod(H,k)=(q,r), replace x
// with q+r*2^m+L. Each pass removes almost m bits above the modulus.
static Big reduce(Big x, unsigned m, Word k) {
    const Big n = (Big(k) << m)-1;
    while (mpz_sizeinbase(x.get_mpz_t(), 2) > m+31) {
        Big high = x >> m;
        mpz_fdiv_r_2exp(x.get_mpz_t(), x.get_mpz_t(), m);
        Word rem = mpz_tdiv_q_ui(high.get_mpz_t(), high.get_mpz_t(), k);
        x += high;
        x += Big(rem) << m;
    }
    return x % n;
}

static Word centered(Word prefix) {
    return std::min(prefix, ~prefix);
}

struct Seed {
    unsigned m;
    Big value, top, middle;
    static constexpr unsigned bits = 192;

    explicit Seed(unsigned width, const Big& a) : m(width), value(a) {
        check(m >= 1024 && m%2 == 0, "need an even exponent >=1024");
        check(a >= 0 && mpz_sizeinbase(a.get_mpz_t(), 2) <= 2*m+222, "seed out of range");
        top = a >> (m/2-bits);
        middle = a >> (3*m/2-bits);
        mpz_fdiv_r_2exp(top.get_mpz_t(), top.get_mpz_t(), bits);
        mpz_fdiv_r_2exp(middle.get_mpz_t(), middle.get_mpz_t(), bits);
    }

    Big exact_root(Word k) const {
        return reduce((value*k*k) << (m/2), m, k);
    }

    Word prefix(Word k, bool& fallback) const {
        // For X=k²*2^(m/2)*A, bracket X/n modulo one from two
        // 192-bit substrings. Each fractional boundary is checked exactly.
        Big lower = (top*k+middle)*k;
        Big upper = lower+k*k+k+2;
        Big first = (lower/k) >> (bits-64);
        Big last = (upper/k) >> (bits-64);
        fallback = first != last;
        if (!fallback) return first.get_ui();
        Big answer = (exact_root(k) << 64)/((Big(k) << m)-1);
        return answer.get_ui();
    }
};

struct SharedSquare {
    unsigned m;
    size_t limbs;
    std::array<std::vector<Word>,4> parts;
    Big high;

    SharedSquare(unsigned width, Big square) : m(width), limbs((m+63)/64) {
        for (auto& part : parts) {
            part.resize(limbs);
            const size_t available = std::min(limbs, mpz_size(square.get_mpz_t()));
            if (available)
                std::memcpy(part.data(), mpz_limbs_read(square.get_mpz_t()), available*sizeof(Word));
            if (m%64) part.back() &= (Word(1) << (m%64))-1;
            square >>= m;
        }
        high = std::move(square);
    }

    // Evaluate C0*k³+C1*k²+C2*k+C3, with a 444-bit tail high*2^m.
    // Keep all three accumulator levels local to the same cache tile.
    void label(Word k, Big& result) const {
        check(k >= (1ul << 30) && k < (1ul << 31), "expected a 31-bit multiplier");
        constexpr size_t tile = 512;
        std::array<Word,tile> first, second;
        Word* out = mpz_limbs_write(result.get_mpz_t(), limbs+2);
        std::array<Word,3> carry{};
        for (size_t pos = 0; pos < limbs; pos += tile) {
            size_t width = std::min(tile, limbs-pos);
            const Word* src = parts[0].data()+pos;
            Word* dests[] = {first.data(), second.data(), out+pos};
            for (size_t level = 0; level < 3; ++level) {
                Word* dst = dests[level];
                std::memcpy(dst, parts[level+1].data()+pos, width*sizeof(Word));
                Word extra = mpn_add_1(dst, dst, width, carry[level]);
                carry[level] = extra+mpn_addmul_1(dst, src, width, k);
                src = dst;
            }
        }
        Big tail = (Big(carry[0])*k+carry[1])*k+carry[2];
        const unsigned leftover = m%64;
        if (leftover) {
            tail <<= 64-leftover;
            tail += out[limbs-1] >> leftover;
            out[limbs-1] &= (Word(1) << leftover)-1;
        }
        tail += high;
        Word rem = mpz_tdiv_q_ui(tail.get_mpz_t(), tail.get_mpz_t(), k);
        if (leftover) {
            out[limbs-1] |= rem << leftover;
            out[limbs] = rem >> (64-leftover);
        } else {
            out[limbs] = rem;
        }
        mpz_limbs_finish(result.get_mpz_t(), limbs+1);
        result += tail;
        // The quotient fits below 2^m, so at most one subtraction remains.
        Big head = result >> m;
        if (head >= k) {
            mpz_fdiv_r_2exp(result.get_mpz_t(), result.get_mpz_t(), m);
            result += 1;
        } else if (head == k-1 && mpz_scan0(result.get_mpz_t(), 0) >= m) {
            result = 0;
        }
    }

    Big independent(Word k) const {
        // Separate scalar dot product with up to 93-bit weights.
        Big sum = high << m;
        Big weight = 1;
        for (int i = 3; i >= 0; --i) {
            Big part;
            mpz_import(part.get_mpz_t(), limbs, -1, sizeof(Word), 0, 0, parts[i].data());
            mpz_addmul(sum.get_mpz_t(), weight.get_mpz_t(), part.get_mpz_t());
            weight *= k;
        }
        return sum % ((Big(k) << m)-1);
    }
};

static void controls() {
    gmp_randclass gen(gmp_randinit_mt);
    gen.seed(24811ul);
    unsigned checked = 0, fallbacks = 0;
    for (unsigned m : {1024,1026,1064,1086,32768,32808,65598}) {
        for (Word k : {1073741825ul,1376684951ul,1879048187ul,2147483647ul}) {
            Big n = (Big(k) << m)-1;
            Big limit = Big(1) << (2*m+222);
            std::vector<Big> values = {0,1,n-1,n,n+1,limit-1,limit-n,n*n-1,
                                       (Big(1) << m)-1,(Big(1) << (2*m))-1};
            for (int j=0; j<6; ++j) values.push_back(gen.get_z_bits(2*m+222));
            for (const Big& a : values) {
                Seed seed(m,a);
                SharedSquare parts(m,a*a);
                Big got;
                parts.label(k, got);
                Big x = ((a*k*k) << (m/2)) % n;
                check(x == seed.exact_root(k) && got == (x*x)%n, "reference mismatch");
                check(got == parts.independent(k), "dot product mismatch");
                bool fallback = false;
                Word prefix = seed.prefix(k, fallback);
                fallbacks += fallback;
                Big direct = (x << 64)/n;
                check(prefix == direct.get_ui(), "prefix mismatch");
                Big d = x;
                if (2*x > n) d = n-x;
                Big fold = (d << 64)/n;
                check(centered(prefix) == fold.get_ui(), "center mismatch");
                ++checked;
            }
        }
    }
    check(fallbacks > 0, "missing exact fallback controls");
    std::cout << "checks " << checked << " " << fallbacks << "\n";
}

int main(int argc, char** argv) try {
    std::cout << std::setprecision(10);
    if (argc == 1) {
        controls();
        return 0;
    }
    check(argc >= 4, "expected m seed k...");
    const unsigned m = std::stoul(argv[1]);
    check(m <= 332192808 && m >= 1024 && m%2 == 0, "bad exponent");
    auto start = Clock::now();
    gmp_randclass gen(gmp_randinit_mt);
    gen.seed(std::stoul(argv[2]));
    Seed seed(m, gen.get_z_bits(2*m+222));
    const double random_seconds = elapsed(start);
    auto multiply = Clock::now();
    Big squared = seed.value*seed.value;
    const double square_seconds = elapsed(multiply);
    SharedSquare parts(m, std::move(squared));
    std::cout << "setup " << random_seconds << " " << square_seconds
              << " " << elapsed(start) << std::endl;
    Big got;
    for (int i=3; i<argc; ++i) {
        const Word k = std::stoul(argv[i]);
        bool fallback = false;
        auto tick = Clock::now();
        Word prefix = seed.prefix(k, fallback);
        parts.label(k, got);
        const double projected = elapsed(tick);
        auto audit = Clock::now();
        check(got == parts.independent(k), "independent projection failed");
        Big x = seed.exact_root(k);
        Big n = (Big(k) << m)-1;
        Big direct = (x << 64)/n;
        check(direct.get_ui() == prefix, "direct prefix failed");
        const double verification = elapsed(audit);
        double baseline = 0;
        if (i == 3) {
            tick = Clock::now();
            Big reference = reduce(x*x,m,k);
            baseline = elapsed(tick);
            check(got == reference, "direct square failed");
        }
        std::cout << "row " << k << " " << centered(prefix) << " " << fallback
                  << " " << mpz_fdiv_ui(got.get_mpz_t(), 2305843009213693951ul)
                  << " " << projected << " " << verification << " " << baseline << std::endl;
    }
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << "\n";
    return 1;
}
