// Independent 62-row match using the 2,3,5,11 part of each scale.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

using std::uint16_t;
using std::uint32_t;
using std::uint64_t;

constexpr uint64_t cap = uint64_t{1} << 35;
constexpr uint32_t wheel_part = 64 * 27 * 25 * 11;

static std::vector<uint64_t> products(std::initializer_list<unsigned> primes) {
    std::vector<uint64_t> values{1};
    for (unsigned prime : primes) {
        const size_t base_count = values.size();
        for (unsigned power = prime; power <= 70; power *= prime) {
            for (size_t i = 0; i < base_count; ++i) {
                const uint64_t value = values[i] * power;
                if (value <= cap) values.push_back(value);
            }
        }
    }
    std::sort(values.begin(), values.end());
    return values;
}

struct Modulus {
    uint32_t p;
    uint64_t reciprocal;

    explicit Modulus(uint32_t prime) : p(prime), reciprocal(UINT64_MAX / prime + 1) {}

    // All inputs are below 2^40 and p < 2^20. Rounding 2^64/p up
    // therefore shifts the quotient by less than 1/p.
    uint32_t reduce(uint64_t x) const {
        const uint64_t quotient = (__uint128_t(x) * reciprocal) >> 64;
        return uint32_t(x - quotient*p);
    }

    uint64_t inverse(uint64_t x) const {
        uint64_t result = 1;
        for (uint32_t e = p-2; e; e >>= 1) {
            if (e & 1) result = reduce(result*x);
            x = reduce(x*x);
        }
        return result;
    }
};

extern "C" uint64_t scan(const uint32_t* records, size_t count, const uint64_t* scales,
                         size_t width, uint64_t* words) {
    const auto low = products({2, 3, 5, 11});
    const auto high = products({7, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67});
    assert(low.size() == 168 && high.size() == 17600 && low.back() == wheel_part);
    assert(count < 65536 && width == 920562);
    std::vector<uint32_t> cofactor;
    std::vector<std::vector<uint32_t>> indices(low.size());
    size_t pairs = 0;
    for (size_t i = 0; i < low.size(); ++i) {
        cofactor.push_back(wheel_part / low[i]);
        assert(cofactor.back() * low[i] == wheel_part);
        for (uint64_t y : high) {
            const uint64_t value = low[i] * y;
            if (value > cap) break;
            const auto* found = std::lower_bound(scales, scales + width, value);
            assert(found < scales + width && *found == value);
            indices[i].push_back(uint32_t(found - scales));
            ++pairs;
        }
    }
    assert(pairs == width);

    // Prime row in the upper 16 bits, one-based head in the lower 16.
    std::vector<uint32_t> heads(1 << 20);
    std::vector<uint16_t> next(high.size());
    uint64_t hits = 0;
    for (size_t k = 0; k < count; ++k) {
        const auto* record = records + 63*k;
        const Modulus mod(record[0]);
        const auto tag = uint32_t(k+1) << 16;
        for (size_t j = 0; j < high.size(); ++j) {
            const auto r = mod.reduce(high[j]);
            const uint32_t head = heads[r];
            next[j] = (head & 0xffff0000U) == tag ? uint16_t(head) : 0;
            heads[r] = tag | uint32_t(j+1);
        }
        for (unsigned row = 0; row < 62; ++row) {
            const uint64_t c = record[row+1];
            if (c == 0) continue;
            const uint64_t root = mod.p - mod.inverse(mod.reduce(c*wheel_part));
            // c*x*y = -1 iff y = -(wheel_part/x)/(c*wheel_part) modulo p.
            for (size_t i = 0; i < low.size(); ++i) {
                const auto head = heads[mod.reduce(root*cofactor[i])];
                if ((head & 0xffff0000U) != tag) continue;
                for (uint16_t link = uint16_t(head); link; link = next[link-1]) {
                    if (size_t(link) > indices[i].size()) continue;
                    const auto address = indices[i][link-1];
                    // Independent native recheck before changing any bit.
                    assert((1 + c*(scales[address] % mod.p)) % mod.p == 0);
                    words[address] &= ~(uint64_t{1} << row);
                    ++hits;
                }
            }
        }
    }
    return hits;
}
