// Low-memory segmented sieve of N=1+(2Rw)^4, for odd primes w below 2^30.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string_view>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;

// The same (exponent, coefficient) data as grid_record_gfn.py.
struct Record {
    Word exponent, coefficient;
};
constexpr Record records[] = {
    {3551793, 599}, {3585539, 275}, {3587843, 35}, {3589103, 1101},
    {3596375, 189}, {3601898, 1183}, {3602429, 1143}, {3604395, 851},
    {3605491, 1365}, {3605944, 65077}, {3606266, 669}, {3606447, 675},
    {3611476, 1087}, {3611815, 861}, {3612300, 1005}, {3614033, 95},
    {3618876, 14641}, {3623185, 951}, {3627541, 1175}, {3629201, 1121},
    {3631472, 753}, {3635707, 639}, {3688853, 879},
};

constexpr Word max_q = 1u << 26;
constexpr Word odd_count = 1u << 29;
constexpr Word block = 1u << 23;
constexpr std::array<Word, 3> cutoffs = {16381, 1u << 24, max_q};

Wide power(Wide base, Word exponent, Word modulus) {
    Wide result = 1;
    while (exponent) {
        if (exponent & 1) result = result*base % modulus;
        base = base*base % modulus;
        exponent >>= 1;
    }
    return result;
}

Wide coefficient(Word q) {
    // Advance 2^e by exponent differences. The low five bits fit in one shift.
    std::array<Wide, 17> jumps;
    jumps[0] = (Wide(1) << 32) % q;
    for (unsigned i = 1; i < jumps.size(); ++i) {
        jumps[i] = jumps[i-1]*jumps[i-1] % q;
    }
    Word previous = 0;
    Wide two_power = 1;
    Wide value = 2;
    for (auto [exponent, k] : records) {
        assert(previous < exponent && exponent < (1u << 22));
        Word gap = exponent - previous;
        previous = exponent;
        two_power = (two_power << (gap & 31)) % q;
        for (Word rest = gap >> 5; rest; rest &= rest-1) {
            two_power = two_power*jumps[__builtin_ctz(rest)] % q;
        }
        value = value*((k*two_power+1) % q) % q;
    }
    return value;
}

struct Strike {
    Word q;
    std::array<Word, 4> next;
};

Strike make_strike(Word q, bool audit) {
    Wide factor = coefficient(q);
    if (audit) {
        Wide direct = 2;
        for (auto [e, k] : records) {
            direct = direct*((1 + k*power(2, e, q)) % q) % q;
        }
        assert(direct == factor);
    }
    assert(factor != 0);
    Wide root = 0;
    for (Word z = 2; z < q; ++z) {
        root = power(z, (q-1)/8, q);
        Wide square = root*root % q;
        if (square*square % q == q-1) break;
    }
    Wide inverse = power(factor, q-2, q);
    Wide w = root*inverse % q;
    Wide step = root*root % q;
    Strike strike{q, {}};
    for (auto &index : strike.next) {
        // Solve 2i+1 = w mod q for the odd-number index i.
        index = Word((w + ((w & 1) ? 0 : q) - 1)/2);
        Wide value = factor*(2*index+1) % q;
        Wide square = value*value % q;
        assert(square*square % q == q-1);
        w = w*step % q;
    }
    return strike;
}

struct Digest {
    Wide count = 0, sum = 0, hash = 14695981039346656037ull;
    Word first = 0, last = 0;

    void add(const std::vector<Wide>& mask, Word begin) {
        for (Word i = 0; i < mask.size(); ++i) {
            for (Wide bits = mask[i]; bits; bits &= bits-1) {
                Word w = 2*(begin + i*64 + __builtin_ctzll(bits)) + 1;
                if (count == 0) first = w;
                last = w;
                ++count;
                sum += w;
                hash = (hash ^ w)*1099511628211ull;
            }
        }
    }
};

void clear_class(std::vector<Wide>& mask, Word begin, Word q, Word& next) {
    for (; next < begin + block; next += q) {
        Word local = next-begin;
        mask[local >> 6] &= ~(Wide(1) << (local & 63));
    }
}

int main(int argc, char** argv) {
    const bool viewer_masks = argc == 2 && std::string_view(argv[1]) == "--viewer-masks";
    if (argc > 1 && !viewer_masks) {
        std::fprintf(stderr, "Usage: %s [--viewer-masks]\n", argv[0]);
        return 1;
    }
    auto log = viewer_masks ? stderr : stdout;
    std::clock_t start = std::clock();
    // Odd integer 2i+1 is composite when composite[i] is true.
    std::vector<bool> composite(max_q/2);
    for (Word p = 3; p*p < max_q; p += 2) {
        if (composite[p/2]) continue;
        for (Word i = p*p/2; i < composite.size(); i += p) {
            composite[i] = true;
        }
    }
    std::vector<std::pair<Word, Word>> multiplier_sieve;
    for (Word p = 3; p < 32768; p += 2) {
        if (!composite[p/2]) multiplier_sieve.emplace_back(p, p*p/2);
    }
    std::vector<Strike> strikes;
    strikes.reserve(988915);
    for (Word q = 9; q < max_q; q += 8) {
        if (composite[q/2]) continue;
        strikes.push_back(make_strike(q, q < 65536 || strikes.size() % 1024 == 0));
    }
    assert(strikes.size() == 988915);
    std::fprintf(log, "Prepared %zu primes in %.3f CPU s\n", strikes.size(),
                double(std::clock()-start)/CLOCKS_PER_SEC);

    std::array<Digest, cutoffs.size()> results{};
    std::vector<Wide> mask(block/64);
    Wide raw = 0;
    for (Word begin = 0; begin < odd_count; begin += block) {
        std::fill(mask.begin(), mask.end(), ~Wide(0));
        if (!begin) mask[0] &= ~Wide(1);
        for (auto& [p, next] : multiplier_sieve) {
            clear_class(mask, begin, p, next);
        }
        for (Wide word : mask) raw += __builtin_popcountll(word);
        auto current = strikes.begin();
        for (unsigned stage = 0; stage < cutoffs.size(); ++stage) {
            while (current != strikes.end() && current->q <= cutoffs[stage]) {
                for (auto& next : current->next) clear_class(mask, begin, current->q, next);
                ++current;
            }
            results[stage].add(mask, begin);
            // Stream the first 2^29 integer positions, covering the original viewer.
            // One block per cutoff, in native 64-bit words, low bit first.
            if (viewer_masks && begin < odd_count/2) {
                if (std::fwrite(mask.data(), sizeof(Wide), mask.size(), stdout) != mask.size()) {
                    std::perror("viewer mask");
                    return 1;
                }
            }
        }
    }
    assert(raw == 54400027 && results[0].count == 16389920);
    std::fprintf(log, "Raw odd primes %llu\n", (unsigned long long)raw);
    for (unsigned i = 0; i < cutoffs.size(); ++i) {
        const auto& d = results[i];
        std::fprintf(log, "cutoff=%u count=%llu sum=%llu hash=%016llx first=%u last=%u\n",
            cutoffs[i], (unsigned long long)d.count, (unsigned long long)d.sum,
            (unsigned long long)d.hash, d.first, d.last);
    }
    std::fprintf(log, "Total CPU seconds %.3f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
    if (viewer_masks && std::fflush(stdout) != 0) {
        std::perror("viewer mask");
        return 1;
    }
}
