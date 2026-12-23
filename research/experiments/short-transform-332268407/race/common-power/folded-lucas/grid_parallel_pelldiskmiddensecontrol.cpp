// Independent q=4 parity and forward power-series division by a degree-216 R.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <numeric>
#include <vector>

using Int = std::int64_t;
using Block = std::array<std::uint64_t, 4>;
using Bytes = std::vector<unsigned char>;
constexpr Int stride = 480;
constexpr Int offset = 17;
constexpr int tail_bytes = 27;

// M=17 mod 120 is nonsquare. Once every valuation through sqrt(max M) is
// even, the remaining cofactor has to be a single prime of exponent one.
static Bytes large_prime_marks(Int width, const std::vector<bool>& composite) {
    const Int maximum = offset + stride * (width - 1);
    std::array<Int, stride> multiples{};
    for (Int m = 1; m < stride; ++m) {
        if (std::gcd(m, stride) != 1) continue;
        for (Int k = 1; k < stride; ++k)
            if (m * k % stride == offset) multiples[m] = k;
        assert(multiples[m]);
    }
    auto first = [&](Int m) {
        const Int j = (m * multiples[m % stride] - offset) / stride;
        assert(0 <= j && j < m && (offset + stride * j) % m == 0);
        return j;
    };
    Bytes marks(width / 8, 255);
    for (Int p = 7; p * p <= maximum; p += 2) {
        if (composite[p]) continue;
        for (Int m = p; m <= maximum; ) {
            // Strike exactly v_p(M) = 1,3,... by skipping the next power.
            const Int higher = m * p;
            Int skip = higher <= maximum ? first(higher) : width;
            for (Int j = first(m); j < width; j += m) {
                if (j == skip) {
                    skip += higher;
                } else {
                    marks[j / 8] &= ~(1u << (j % 8));
                }
            }
            if (higher > maximum / p) break;
            m = higher * p;
        }
    }
    return marks;
}

static Int add_small_prime_marks(Bytes& marks, const std::vector<bool>& composite) {
    const Int maximum = offset + stride * (8 * Int(marks.size()) - 1);
    Int added = 0;
    for (Int p = 7; p * p <= maximum; p += 2) {
        if (composite[p] || (p % 120 != 17 && p % 120 != 113)) continue;
        for (Int u = 1; p * u * u <= maximum; u += 2) {
            const Int n = p * u * u;
            if (n % stride != offset) continue;
            bool even = true;
            for (Int a = u; a % p == 0; a /= p) even = !even;
            if (!even) continue;
            const Int j = (n - offset) / stride;
            assert(!(marks[j / 8] & (1u << (j % 8))));
            marks[j / 8] |= 1u << (j % 8);
            ++added;
        }
    }
    return added;
}

struct Cancellation {
    Block product{};
    unsigned char quotient = 0;
};

static std::array<Cancellation, 256> byte_table(const char* hex) {
    Block polynomial{};
    for (const char* digit = hex; *digit; ++digit) {
        const std::uint64_t nibble = *digit <= '9' ? *digit - '0' : *digit - 'a' + 10;
        assert(nibble < 16 && !(polynomial.back() >> 60));
        for (int i = 3; i > 0; --i)
            polynomial[i] = (polynomial[i] << 4) | (polynomial[i - 1] >> 60);
        polynomial[0] = (polynomial[0] << 4) | nibble;
    }
    assert((polynomial[0] & 1) && (polynomial[3] >> 24) == 1);
    std::array<Cancellation, 256> table{};
    std::array<bool, 256> present{};
    for (int x = 0; x < 256; ++x) {
        Block product{};
        for (int bit = 0; bit < 8; ++bit) {
            if (!(x & (1 << bit))) continue;
            for (int i = 0; i < 4; ++i) {
                product[i] ^= polynomial[i] << bit;
                if (bit && i) product[i] ^= polynomial[i - 1] >> (64 - bit);
            }
        }
        const unsigned low = product[0] & 255;
        assert(!present[low]);
        present[low] = true;
        table[low] = {product, static_cast<unsigned char>(x)};
    }
    return table;
}

static Bytes quotient_tail(const Bytes& marks, const char* polynomial) {
    const auto table = byte_table(polynomial);
    Bytes tail(tail_bytes);
    Block pending{};
    const auto start = marks.size() - tail.size();
    for (std::size_t pos = 0; pos < marks.size(); ++pos) {
        pending[0] ^= marks[pos];
        const auto& entry = table[pending[0] & 255];
        for (int i = 0; i < 4; ++i) pending[i] ^= entry.product[i];
        assert(!(pending[0] & 255));
        for (int i = 0; i < 3; ++i)
            pending[i] = (pending[i] >> 8) | (pending[i + 1] << 56);
        pending[3] >>= 8;
        if (pos >= start) tail[pos - start] = entry.quotient;
    }
    return tail;
}

int main(int argc, char** argv) {
    assert(argc == 3);
    const int bits = std::atoi(argv[1]);
    assert(bits >= 8 && bits <= 27);
    const Int width = Int(1) << bits;
    const Int maximum = offset + stride * (width - 1);
    const auto begin = std::clock();
    Int bound = 0;
    while ((bound + 1) * (bound + 1) <= maximum) ++bound;
    std::vector<bool> composite(bound + 1);
    for (Int p = 2; p * p <= bound; ++p)
        if (!composite[p])
            for (Int n = p * p; n <= bound; n += p)
                composite[n] = true;
    Bytes marks = large_prime_marks(width, composite);
    const Int added = add_small_prime_marks(marks, composite);
    const auto divided = std::clock();
    Bytes tail = quotient_tail(marks, argv[2]);
    const auto done = std::clock();
    std::fprintf(stderr, "Bound, small-prime marks, sieve and division CPU seconds %lld %lld %.6f %.6f\n",
        (long long)bound, (long long)added, double(divided - begin) / CLOCKS_PER_SEC,
        double(done - divided) / CLOCKS_PER_SEC);
    if (std::fwrite(marks.data(), 1, marks.size(), stdout) != marks.size()) return 1;
    return std::fwrite(tail.data(), 1, tail.size(), stdout) == tail.size() ? 0 : 1;
}
