// Single-thread trial factoring for sieve_limit < 2*p*k+1 < 2^90.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using Word = uint64_t;
using Wide = __uint128_t;
constexpr unsigned sieve_limit = 16384;
constexpr unsigned block = 1 << 20;
constexpr unsigned lanes = 4;

static Word high(Wide x) { return Word(x >> 64); }

static Word negative_inverse(Word odd) {
    Word inv = (3 * odd) ^ 2;  // Five correct bits for every odd input.
    for (int i = 0; i < 4; ++i) inv *= 2 - odd * inv;
    return -inv;
}

// Let B = 2^64. Cancel two low limbs of x^2 by adding multiples of q.
// At each cancellation the sum of the two low words is zero or B.
// With x < 2q, the output is below q + 4q^2/B^2 < 2q. All partial
// products involving a high limb have at most 91 bits.
static inline Wide square(Wide x, Wide q, Word inverse) {
    const Word a = Word(x), b = high(x), low = Word(q), top = high(q);
    const Wide aa = Wide(a) * a;
    const Word m0 = Word(aa) * inverse;
    const Wide middle = Wide(2 * b) * a + high(aa) + Wide(m0) * top
                      + high(Wide(m0) * low) + (Word(aa) != 0);
    const Word m1 = Word(middle) * inverse;
    return Wide(b) * b + high(middle) + Wide(m1) * top
         + high(Wide(m1) * low) + (Word(middle) != 0);
}

struct Powers {
    unsigned suffix = 0;
    uint32_t exponent;
    Wide initial;
    unsigned inverse_bits = 0;

    explicit Powers(uint32_t p) : exponent(p + 128) {
        // For a prefix e of p+128, keep x = 2^(128-e) mod q. The final
        // prefix gives 2^(-p), so a factor yields 1 or q+1 in [0,2q).
        while ((exponent >> suffix) > 128) ++suffix;
        initial = Wide(1) << (128 - (exponent >> suffix));
        // For the next prefix 128+d, (1+t*q)/2^d represents 2^(-d)
        // when t = -1/q mod 2^d. Up to 38 bits, t*q+1 fits in Wide.
        const unsigned d = (exponent >> (suffix - 1)) - 128;
        if (d <= 38) {
            inverse_bits = d;
            --suffix;
        }
    }

    void compute(const std::array<Wide, lanes>& q, std::array<Wide, lanes>& x) const {
        Word inverse[lanes];
        for (unsigned j = 0; j < lanes; ++j) {
            inverse[j] = negative_inverse(Word(q[j]));
            x[j] = initial;
            if (inverse_bits) {
                const Word t = inverse[j] & ((Word(1) << inverse_bits) - 1);
                x[j] = (t * q[j] + 1) >> inverse_bits;
            }
        }
        for (int i = int(suffix) - 1; i >= 0; --i) {
            const bool halve = ((exponent >> i) & 1) != 0;
            #pragma clang loop unroll(full)
            for (unsigned j = 0; j < lanes; ++j) {
                Wide v = square(x[j], q[j], inverse[j]);
                if (halve) v = (v + (Word(v) & 1 ? q[j] : 0)) >> 1;
                x[j] = v;
            }
        }
    }
};

// Below 2^64 one Montgomery cancellation suffices. For a prefix t
// of p+64, x represents 2^(64-t) mod q. Squaring and dividing by
// 2^64 doubles t. Halving for a set bit appends the final one.
struct SmallPowers {
    uint32_t exponent;
    unsigned suffix = 0;
    Word initial;

    explicit SmallPowers(uint32_t p) : exponent(p+64) {
        while ((exponent >> suffix) > 64) ++suffix;
        initial = Word(1) << (64 - (exponent >> suffix));
    }

    void compute(const std::array<Wide, lanes>& q, std::array<Wide, lanes>& result) const {
        Word mod[lanes], inverse[lanes], x[lanes];
        for (unsigned j = 0; j < lanes; ++j) {
            mod[j] = Word(q[j]);
            inverse[j] = -negative_inverse(mod[j]);
            x[j] = initial < mod[j] ? initial : initial % mod[j];
        }
        for (int i = int(suffix)-1; i >= 0; --i) {
            const bool halve = (exponent >> i) & 1;
            #pragma clang loop unroll(full)
            for (unsigned j = 0; j < lanes; ++j) {
                const Wide product = Wide(x[j])*x[j];
                const Word m = Word(product)*inverse[j];
                // product and m*q have equal low words. Their difference
                // divided by 2^64 is in (-q,q). Add q on a borrow, then
                // halve in two pieces so even a 64-bit q cannot overflow.
                const Word a = high(product);
                const Word b = high(Wide(m)*mod[j]);
                Word v = a - b + (a < b ? mod[j] : 0);
                if (halve) v = (v >> 1) + ((v & 1) ? (mod[j] >> 1) + 1 : 0);
                x[j] = v;
            }
        }
        for (unsigned j = 0; j < lanes; ++j) result[j] = x[j];
    }
};

struct Strike {
    unsigned prime, residue;
};

static std::vector<Strike> prepare(Word stride) {
    std::vector<bool> marked(sieve_limit + 1);
    std::vector<Strike> strikes;
    for (unsigned s = 3; s <= sieve_limit; s += 2) {
        if (marked[s]) continue;
        for (unsigned i = s * s; i <= sieve_limit; i += 2 * s) marked[i] = true;
        if (stride % s == 0) continue;
        Word base = stride % s, inv = 1;
        for (unsigned e = s - 2; e; e >>= 1) {
            if (e & 1) inv = inv * base % s;
            base = base * base % s;
        }
        strikes.push_back({s, unsigned(s - inv)});
    }
    return strikes;
}

static Word parse(std::string_view arg) {
    Word value;
    auto end = arg.data() + arg.size();
    auto result = std::from_chars(arg.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("invalid integer");
    return value;
}

static std::string decimal(Wide n) {
    std::string digits;
    do {
        digits.push_back(char('0' + n % 10));
        n /= 10;
    } while (n);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

static void screen(Word p, Word first, Word last) {
    if (p < 131 || p > 0x7fffffff || !(p & 1)) throw std::invalid_argument("unsupported exponent");
    for (Word s = 3; s * s <= p; s += 2)
        if (p % s == 0) throw std::invalid_argument("composite exponent");
    const Word stride = 2 * p;
    auto divisor = [=](Word k) { return Wide(stride) * k + 1; };
    if (last < first || divisor(first) <= sieve_limit || divisor(last) >= (Wide(1) << 90))
        throw std::invalid_argument("outside supported factor interval");
    auto start = std::chrono::steady_clock::now();
    const auto strikes = prepare(stride);
    const Powers powers(p);
    const SmallPowers small(p);
    std::vector<uint8_t> keep(block);
    std::vector<Wide> hits;
    std::array<Wide, lanes> q{}, x{};
    Word tested = 0;
    unsigned count = 0;
    auto batch = [&]() {
        for (unsigned i = count; i < lanes; ++i) q[i] = q[0];
        if (q[count-1] < (Wide(1) << 64)) small.compute(q, x);
        else powers.compute(q, x);
        for (unsigned i = 0; i < count; ++i) {
            if (x[i] == 1 || x[i] == q[i] + 1) hits.push_back(q[i]);
        }
        tested += count;
        count = 0;
    };
    for (Word begin = first; ; begin += block) {
        unsigned length = unsigned(std::min<Word>(block, last - begin + 1));
        for (unsigned i = 0; i < length; ++i) {
            unsigned mod8 = (stride * (begin + i) + 1) & 7;
            keep[i] = mod8 == 1 || mod8 == 7;
        }
        for (auto [s, residue] : strikes) {
            unsigned offset = (residue + s - begin % s) % s;
            for (unsigned i = offset; i < length; i += s) keep[i] = 0;
        }
        for (unsigned i = 0; i < length; ++i) {
            if (keep[i]) {
                q[count++] = divisor(begin + i);
                if (count == lanes) batch();
            }
        }
        if (last - begin < block) break;
    }
    if (count) batch();
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("p=%" PRIu64 " first_k=%" PRIu64 " last_k=%" PRIu64 " raw_k=%" PRIu64 "\n",
                p, first, last, last - first + 1);
    std::printf("first_q=%s last_q=%s\n", decimal(divisor(first)).c_str(), decimal(divisor(last)).c_str());
    std::printf("sieve_limit=%u powmod_count=%" PRIu64 " factors=[", sieve_limit, tested);
    for (size_t i = 0; i < hits.size(); ++i) std::printf("%s%s", i ? ", " : "", decimal(hits[i]).c_str());
    std::printf("]\nwall_seconds=%.6f raw_k_per_second=%.2f\n", elapsed, (last - first + 1) / elapsed);
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("expected exponent first_k last_k");
        screen(parse(argv[1]), parse(argv[2]), parse(argv[3]));
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
