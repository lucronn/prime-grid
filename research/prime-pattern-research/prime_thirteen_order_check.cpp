// Usage: order-check COVERAGE_DIRECTORY OPPORTUNITIES.bin HITS.bin
// Read the prize suffix of records.bin (7 bytes per row) and all of more.bin.
// Each additional stream contains three little-endian uint32_t per exponent
// surviving k <= 32, in ascending order. Bit k-33 is uncensored in both files.
// Compare Q primality by sieving and verify order only for hits and a sample.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <vector>

#ifdef NDEBUG
#error "The stream checks require assertions"
#endif

namespace {
constexpr unsigned low = 333'000'000, high = 450'000'000;
constexpr unsigned historical = 4'847'601, prize = 5'914'770, eligible = 5'107'068;
constexpr unsigned limit = 340'000;
static_assert(uint64_t{limit} * limit > 256ULL * high + 1);
constexpr unsigned period = 3 * 5 * 7 * 11 * 13;
constexpr unsigned slots = 24 * period;
using Mask = std::array<uint32_t, 3>;

uint32_t little(const unsigned char* b) {
    return b[0] | (uint32_t{b[1]} << 8) | (uint32_t{b[2]} << 16) | (uint32_t{b[3]} << 24);
}

Mask read_mask(std::ifstream& input) {
    unsigned char bytes[12];
    input.read(reinterpret_cast<char*>(bytes), sizeof(bytes));
    assert(input);
    return {little(bytes), little(bytes+4), little(bytes+8)};
}

struct Candidate {
    unsigned p, first;
    Mask remaining, hits;
};

std::vector<unsigned> primes() {
    std::vector<bool> composite(limit+1);
    std::vector<unsigned> result;
    for (unsigned r = 2; r <= limit; ++r) {
        if (composite[r]) continue;
        result.push_back(r);
        if (r <= limit/r) {
            for (unsigned n = r*r; n <= limit; n += r) composite[n] = true;
        }
    }
    return result;
}

unsigned inverse(unsigned a, unsigned r) {
    int64_t x = 1, y = 0;
    unsigned u = a, v = r;
    while (v) {
        const unsigned quotient = u/v, remainder = u%v;
        const int64_t next = x - quotient*y;
        x = y;
        y = next;
        u = v;
        v = remainder;
    }
    assert(u == 1);
    return unsigned((x+r)%r);
}

struct Strike {
    unsigned next, step;
};

// For p = low + residue + 4i, Q = q0 + 8ki. Each prime r not dividing
// 8k crosses out just one class i mod r. The other primes never divide Q.
// All Q exceed the largest sieving prime, so every crossing is proper.
struct Progression {
    unsigned k, residue;
    std::vector<uint8_t> pattern;
    std::vector<Strike> strikes;

    Progression(unsigned multiplier, unsigned mod4, const std::vector<unsigned>& divisors)
        : k(multiplier), residue(mod4), pattern(period, 1) {
        const uint64_t q0 = 2ULL*k*(low + residue) + 1;
        const uint64_t last = 2ULL*k*(high - 4 + residue) + 1;
        assert(q0 % 8 == 1 || q0 % 8 == 7);
        for (unsigned r : divisors) {
            if (uint64_t{r}*r > last) break;
            if ((8*k) % r == 0) continue;
            const unsigned first = (r - q0%r) * inverse(8*k, r) % r;
            assert((q0 + 8ULL*k*first) % r == 0);
            if (r <= 13) {
                for (unsigned i = first; i < period; i += r) pattern[i] = 0;
            } else {
                strikes.push_back({first, r});
            }
        }
    }

    void sieve(std::vector<uint8_t>& flags) {
        for (unsigned i = 0; i < slots; i += period)
            std::copy(pattern.begin(), pattern.end(), flags.begin()+i);
        for (auto& strike : strikes) {
            unsigned i = strike.next;
            for (; i < slots; i += strike.step) flags[i] = 0;
            strike.next = i - slots;
        }
    }
};

bool divides(unsigned p, uint64_t q) {
    using Wide = unsigned __int128;
    uint64_t acc = 1, value = 2;
    while (p) {
        if (p & 1) acc = Wide(acc)*value % q;
        value = Wide(value)*value % q;
        p >>= 1;
    }
    return acc == 1;
}

struct Counts {
    unsigned opportunities = 0, hits = 0;
};

using Table = std::array<Counts, 129>;
Table all{}, censored{};
unsigned negatives = 0;

void report(const char* label, const Table& table, unsigned begin, unsigned end) {
    Counts total;
    long double expected = 0;
    for (unsigned k = begin; k <= end; ++k) {
        total.opportunities += table[k].opportunities;
        total.hits += table[k].hits;
        expected += static_cast<long double>(table[k].opportunities)/k;
    }
    std::printf("%s k=%u..%u prime_Q=%u hits=%u sum_1/k=%.14Lf\n",
                label, begin, end, total.opportunities, total.hits, expected);
}

void check_block(unsigned start, std::array<std::vector<Candidate>, 2>& rows,
                 std::vector<Progression>& progressions) {
    std::vector<uint8_t> flags(slots);
    for (auto& progression : progressions) {
        progression.sieve(flags);
        const unsigned k = progression.k, word = (k-33)/32;
        const uint32_t bit = uint32_t{1} << ((k-33)%32);
        for (auto& row : rows[progression.residue/2]) {
            if (!flags[(row.p-start)/4]) continue;
            // XOR the independent prediction. The final zero test covers
            // excluded residues, composite Q and missing opportunities too.
            row.remaining[word] ^= bit;
            const bool hit = (row.hits[word] & bit) != 0;
            ++all[k].opportunities;
            all[k].hits += hit;
            if (!row.first || k <= row.first) {
                ++censored[k].opportunities;
                censored[k].hits += hit;
            }
            // First negative and every 1024 thereafter for each k, in
            // block order, then residue 1 before 3, then p ascending.
            if (hit || (all[k].opportunities - all[k].hits) % 1024 == 1) {
                assert(divides(row.p, 2ULL*k*row.p + 1) == hit);
                negatives += !hit;
            }
        }
    }
    for (auto& group : rows) {
        for (const auto& row : group) {
            if (row.remaining != Mask{}) {
                std::fprintf(stderr, "Opportunity mask mismatch at p=%u\n", row.p);
                std::exit(1);
            }
        }
        group.clear();
    }
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const std::filesystem::path directory(argv[1]);
    auto open = [](const std::filesystem::path& path, uintmax_t size) {
        assert(std::filesystem::file_size(path) == size);
        return std::ifstream(path, std::ios::binary);
    };
    auto records = open(directory/"records.bin", 7*(historical+prize));
    auto more = open(directory/"more.bin", prize);
    auto opportunities = open(argv[2], 12*eligible);
    auto hits = open(argv[3], 12*eligible);
    records.seekg(7*historical);

    const auto divisors = primes();
    std::vector<Progression> progressions;
    for (unsigned k = 33; k <= 128; ++k) {
        for (unsigned residue : {1U, 3U}) {
            const unsigned q8 = (2*k*residue + 1) % 8;
            if (q8 == 1 || q8 == 7) progressions.emplace_back(k, residue, divisors);
        }
    }
    assert(progressions.size() == 96);
    std::array<std::vector<Candidate>, 2> rows;
    unsigned start = low, previous = low, count = 0;
    for (unsigned i = 0; i < prize; ++i) {
        unsigned char record[7];
        records.read(reinterpret_cast<char*>(record), sizeof(record));
        assert(records);
        const unsigned p = little(record), first = more.get();
        assert(more && first <= 128 && record[6] == (first <= 32 ? first : 0));
        assert(p > previous && p < high && (p & 1));
        previous = p;
        if (record[6]) continue;
        while (p >= start + 4*slots) {
            check_block(start, rows, progressions);
            start += 4*slots;
        }
        const Mask allowed = read_mask(opportunities), actual = read_mask(hits);
        unsigned earliest = 0;
        for (unsigned j = 0; j < actual.size(); ++j) {
            assert((actual[j] & ~allowed[j]) == 0);
            if (!earliest && actual[j]) earliest = 33 + 32*j + std::countr_zero(actual[j]);
        }
        assert(earliest == first);
        rows[(p%4)/2].push_back({p, first, allowed, actual});
        ++count;
    }
    check_block(start, rows, progressions);
    assert(count == eligible);
    std::printf("Rows=%u checked_nonhits=%u\n", count, negatives);
    for (unsigned begin : {33U, 65U}) {
        const unsigned end = begin == 33 ? 64 : 128;
        report("uncensored", all, begin, end);
        report("censored", censored, begin, end);
    }
}
