// Count s by building the exact gcd of 1+4s^2 with the odd lcm through N.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <vector>

using Word = std::uint32_t;
using Integer = std::uint64_t;
constexpr Word limit = 10'000'000;
constexpr Word label_limit = 200'000'000;

struct Roots {
    Word prime, modulus, first, second;
};

struct FactorPower {
    Word prime, modulus, offset;
};

Integer root_of_minus_one(Word p) {
    for (Integer a = 2; a < p; ++a) {
        Integer value = 1, b = a;
        for (Word e = (p-1)/4; e; e >>= 1) {
            if (e & 1) value = value*b % p;
            b = b*b % p;
        }
        if (value*value % p == p-1) return value;
    }
    std::abort();
}

std::vector<Roots> progressions(std::vector<FactorPower>& smooth) {
    std::vector<bool> composite(limit+1);
    for (Word i = 2; i*i <= limit; ++i) {
        if (!composite[i]) {
            for (Word j = i*i; j <= limit; j += i) composite[j] = true;
        }
    }
    std::vector<Roots> roots;
    for (Word p = 3; p <= limit; p += 2) {
        if (composite[p]) continue;
        // To test s itself for smoothness allow every power up to the label bound.
        for (Word power = p; ; power *= p) {
            smooth.push_back({p, power, (power-1)/2});
            if (power > label_limit/p) break;
        }
        if (p%4 != 1) continue;
        Integer r = root_of_minus_one(p);
        for (Word power = p; ; power *= p) {
            assert((r*r+1) % power == 0);
            // s=2i+1, giving 4i+2 = +/- r modulo this odd prime power.
            Integer i = (r+power-2) * ((3*power+1)/4) % power;
            roots.push_back({p, power, Word(i), Word(power-1-i)});
            if (power > limit/p) break;
            // For the next power the inverse of -2r modulo p equals r/2.
            Integer correction = ((r*r+1)/power % p)*r % p;
            if (correction & 1) correction += p;
            r += (correction/2)*power;
        }
    }
    return roots;
}

int main() {
    const auto started = std::clock();
    std::vector<FactorPower> smooth;
    auto roots = progressions(smooth);
    constexpr Word block = 1 << 20;
    std::vector<Integer> products(block);
    std::vector<Word> small_part(block);
    std::vector<Word> accepted;
    Word count = 0, kept = 0;
    Integer sum = 0;
    for (Word start = 0; start < label_limit/2; start += block) {
        const Word length = std::min(block, label_limit/2-start);
        std::fill_n(products.begin(), length, Integer(1));
        std::fill_n(small_part.begin(), length, Word(1));
        for (auto& row : smooth) {
            for (; row.offset < length; row.offset += row.modulus) {
                small_part[row.offset] *= row.prime;
            }
            row.offset -= length;
        }
        for (auto& row : roots) {
            auto apply = [&](Word& offset) {
                for (; offset < length; offset += row.modulus) products[offset] *= row.prime;
                offset -= length;
            };
            apply(row.first);
            apply(row.second);
        }
        accepted.clear();
        for (Word i = 0; i < length; ++i) {
            Integer s = 2*(start+i)+1;
            if (products[i] == 1 + 4*s*s) {
                ++count;
                sum += s;
                if (small_part[i] == s) {
                    accepted.push_back(Word(s));
                    ++kept;
                }
            }
        }
        std::cout.write(reinterpret_cast<const char*>(accepted.data()), accepted.size()*sizeof(Word));
    }
    assert(count == 14'133'865 && sum == 1'239'330'960'667'161);
    assert(kept == 11'665'336);
    std::cerr << roots.size() << " norm prime powers, " << count << " labels, "
              << kept << " smooth, "
              << double(std::clock()-started)/CLOCKS_PER_SEC << " CPU seconds\n";
}
