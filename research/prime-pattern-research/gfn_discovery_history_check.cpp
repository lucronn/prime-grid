// Independent packed-bit census for the two historical GFN intervals.
// stdout contains n, block, capped valuation, depth, population and balanced count.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable census assertions
#endif

using Word = std::uint64_t;
using Bits = std::vector<Word>;
constexpr unsigned span = 1u << 21;  // Block width in m = B/2.

static void erase(Bits& bits, unsigned i) {
    bits[i/64] &= ~(Word{1} << (i%64));
}

static bool contains(const Bits& bits, unsigned i) {
    return (bits[i/64] >> (i%64)) & 1;
}

static Bits eligible(unsigned lo, unsigned hi) {
    // An odd perfect power times any nonnegative power of two is ineligible.
    Bits result((hi-lo)/64, ~Word{0});
    for (unsigned m = lo+(3-lo%3)%3; m < hi; m += 3) {
        erase(result, m-lo);
    }
    auto remove_towers = [&](Word odd) {
        for (Word m = odd; m < hi; m *= 2) {
            if (m >= lo) erase(result, m-lo);
        }
    };
    remove_towers(1);
    for (Word a = 3; a*a < hi; a += 2) {
        for (Word odd = a*a; odd < hi; odd *= a) {
            remove_towers(odd);
        }
    }
    return result;
}

#ifndef GFN_HISTORY_SIEVE_ONLY
static Bits products(unsigned lo, unsigned hi) {
    Bits result((hi-lo)/64);
    // Enumerate by the larger factor v.  The strict upper ratio excludes v = 2u.
    for (unsigned v = 2; v*v < 2*hi; ++v) {
        if (v%3 == 0) continue;
        unsigned first = std::max(v/2+1, (lo+v-1)/v);
        unsigned last = std::min(v-1, (hi-1)/v);
        for (unsigned u = first; u <= last; ++u) {
            unsigned i = u*v-lo;
            result[i/64] |= Word{1} << (i%64);
        }
    }
    return result;
}
#endif

static bool is_prime(unsigned q) {
    for (unsigned j = 3; j*j <= q; j += 2) {
        if (q%j == 0) return false;
    }
    return true;  // All progression entries are odd and exceed 1.
}

static Word power(Word a, unsigned k, unsigned q) {
    Word x = 1;
    while (k != 0) {
        if (k & 1) x = x*a%q;
        a = a*a%q;
        k >>= 1;
    }
    return x;
}

static void screen(Bits& live, unsigned lo, unsigned hi, unsigned n, unsigned q) {
    const unsigned degree = 1u << n;
    Word z = 0;
    for (unsigned seed = 2; seed < q; ++seed) {
        z = power(seed, (q-1)/(2*degree), q);
        if (power(z, degree, q) == q-1) break;
    }
    assert(power(z, degree, q) == q-1);
    // A pair ±z of roots in B marks the two residue classes ±z/2 in m.
    const Word step = z*z%q;
    const Word first = z*((q+1)/2)%q;
    Word residue = first;
    const unsigned offset = lo%q;
    for (unsigned j = 0; j < degree/2; ++j) {
        assert(j == 0 || (residue != first && residue != q-first));
        for (unsigned rem : {unsigned(residue), unsigned(q-residue)}) {
            unsigned start = rem >= offset ? rem-offset : rem+q-offset;
            for (unsigned i = start; i < hi-lo; i += q) {
                erase(live, i);
            }
        }
        residue = residue*step%q;
    }
    assert(residue == q-first);
}

#ifndef GFN_HISTORY_SIEVE_ONLY
struct Counts {
    unsigned all = 0;
    unsigned balanced = 0;
};

using Block = std::array<std::array<Counts, 2>, 5>;

static void summarize(std::vector<Block>& blocks, unsigned stage,
                      const Bits& live, const Bits& balanced) {
    std::array<Word, 5> masks{};
    for (unsigned bit = 0; bit < 64; ++bit) {
        // m is odd in the first stratum. Bits 0,16,32,48 belong to the last.
        masks[__builtin_ctz(bit | 16u)] |= Word{1} << bit;
    }
    for (unsigned i = 0; i < live.size(); ++i) {
        Block& block = blocks[i/(span/64)];
        for (unsigned v = 0; v < masks.size(); ++v) {
            Word available = masks[v] & live[i];
            block[v][stage].all += __builtin_popcountll(available);
            block[v][stage].balanced += __builtin_popcountll(available & balanced[i]);
        }
    }
}

static void occupancy(unsigned n, unsigned lo, unsigned hi, const Bits& live,
                      const std::vector<unsigned>& bases) {
    constexpr double density = 1.781072417990198;
    std::vector<unsigned> prefix(span/64+1);
    unsigned groups = 0, kept = 0, dropped = 0, contiguous = 0, spread = 0;
    auto report = bases.begin();
    for (unsigned start = lo; start < hi; start += span) {
        const unsigned first_word = (start-lo)/64;
        for (unsigned i = 0; i < span/64; ++i) {
            prefix[i+1] = prefix[i] + __builtin_popcountll(live[first_word+i]);
        }
        const unsigned survivors = prefix.back();
        // log(2) converts the binary height to a natural logarithm.
        const double height = (1u << n)*std::log(2*start+span);
        const unsigned m = std::lround(survivors*density*27/height);
        assert(m > 0 && m <= 64);
        const unsigned c = survivors/m;
        groups += m;
        kept += m*c;
        Word runs = 0, residues = 0;
        while (report != bases.end() && *report < 2*(start+span)) {
            const unsigned base = *report++;
            assert(base >= 2*start);
            const unsigned offset = base/2-start;
            const Word preceding = (Word{1} << (offset%64))-1;
            const unsigned rank = prefix[offset/64] +
                __builtin_popcountll(live[first_word+offset/64] & preceding);
            assert(rank < survivors);
            std::cerr << "rank " << n << ' ' << base << ' ' << rank << '\n';
            if (rank >= m*c) {
                ++dropped;
                continue;
            }
            runs |= Word{1} << (rank/c);
            residues |= Word{1} << (rank%m);
        }
        contiguous += __builtin_popcountll(runs);
        spread += __builtin_popcountll(residues);
    }
    assert(report == bases.end());
    std::cerr << n << " groups, kept, dropped reports, occupied contiguous and spread "
              << groups << ' ' << kept << ' ' << dropped << ' '
              << contiguous << ' ' << spread << '\n';
}

static void check_reports(unsigned n, unsigned lo, unsigned hi, const Bits& live,
                          const Bits& balanced, const std::vector<unsigned>& primes) {
    std::ifstream file("gfn_discovery_history.tsv");
    assert(file);
    std::string line;
    std::vector<unsigned> eligible_bases;
    unsigned previous = 0, reports = 0, product_hits = 0, by16 = 0, by32 = 0;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        unsigned level, base;
        std::istringstream record(line);
        assert(record >> level >> base);
        assert(level == 16 || level == 17);
        if (level != n) continue;
        unsigned m = base/2;
        assert(base%2 == 0 && lo <= m && m < hi && previous < base);
        previous = base;
        ++reports;
        for (unsigned q : primes) assert(power(base, 1u << n, q) != q-1);
        if (!contains(live, m-lo)) continue;
        eligible_bases.push_back(base);
        by16 += base%16 == 0;
        by32 += base%32 == 0;
        bool hit = false;
        for (unsigned u = 1; u*u < m; ++u) {
            if (2*u*u > m && m%u == 0) {
                hit = true;
                break;
            }
        }
        assert(hit == contains(balanced, m-lo));
        product_hits += hit;
    }
    assert(reports > 0);
    std::cerr << n << " reports, eligible, products, divisible by 16 and 32 "
              << reports << ' ' << eligible_bases.size() << ' ' << product_hits << ' '
              << by16 << ' ' << by32 << '\n';
    occupancy(n, lo, hi, live, eligible_bases);
}

static void census(unsigned n, unsigned first, unsigned end) {
    const unsigned lo = first*span, hi = end*span;
    Bits live = eligible(lo, hi);
    const Bits balanced = products(lo, hi);
    constexpr std::array<unsigned, 2> depths{24, 27};
    std::vector<Block> blocks(end-first);
    std::vector<unsigned> primes;
    const unsigned delta = 2u << n;
    unsigned q = 1+delta;
    for (unsigned stage = 0; stage < depths.size(); ++stage) {
        for (; q < (1u << depths[stage]); q += delta) {
            if (!is_prime(q)) continue;
            primes.push_back(q);
            screen(live, lo, hi, n, q);
        }
        summarize(blocks, stage, live, balanced);
    }
    check_reports(n, lo, hi, live, balanced, primes);
    for (unsigned b = first; b < end; ++b) {
        for (unsigned v = 1; v <= 5; ++v) {
            for (unsigned stage = 0; stage < depths.size(); ++stage) {
                const auto& totals = blocks[b-first][v-1][stage];
                std::cout << n << ' ' << b << ' ' << v << ' ' << depths[stage]
                          << ' ' << totals.all << ' ' << totals.balanced << '\n';
            }
        }
    }
}

int main() {
    census(16, 64, 144);
    census(17, 16, 64);
}
#endif
