// Independent step-first search for the 22 side primes. See prime_thirteen_sides.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Keep the coverage checks enabled.
#endif

namespace {
using Word = std::uint64_t;
constexpr int limit = 536'838'145;
constexpr int wheel = 30'030;
constexpr int width = 64 * wheel;
constexpr int blocks = (limit + width - 1) / width;
constexpr std::array<int, 10> filters{17, 19, 23, 29, 31, 37, 41, 43, 47, 53};
constexpr int first_regular = filters.back() + 7;
constexpr int max_step = (limit - 13) / 12;

// Pack odd integers in ascending order. Save the sieve at 997 to find the
// last rival even when it fails the full test. Handle 1 and 2 explicitly.
class Sieve {
    std::vector<Word> composite, partial;
    std::vector<int> large_primes;

    static bool passes(int n, const std::vector<Word>& bits) {
        return n == 2 || (n > 2 && (n & 1) && !(bits[n >> 7] >> ((n >> 1) & 63) & 1));
    }

public:
    Sieve() : composite((limit >> 7) + 1) {
        for (int p = 3; p*p <= limit; p += 2) {
            if (!prime(p)) continue;
            if (p > 997) large_primes.push_back(p);
            for (int n = p*p; n <= limit; n += 2*p)
                composite[n >> 7] |= Word{1} << ((n >> 1) & 63);
            if (p == 997) partial = composite;
        }
        assert(partial.size() == composite.size());
    }

    bool prime(int n) const { return passes(n, composite); }
    bool survives(int n) const { return passes(n, partial); }

    int least_factor(int n) const {
        assert(survives(n) && !prime(n));
        for (int p : large_primes) {
            if (p*p > n) break;
            if (n % p == 0) return p;
        }
        assert(false);
        return 0;
    }
};

struct Clue {
    int row, x;
    int offset(int d) const { return row*d + x; }
};
using Picture = std::vector<Clue>;

Picture picture(const Sieve& sieve, int op) {
    Picture marks;
    for (int r = 0; r < 13; ++r) {
        for (int x = -6; x <= 6; ++x) {
            if (x && sieve.prime(14'933'623 + wheel*r + x))
                marks.push_back({op & 2 ? 12-r : r, op & 1 ? -x : x});
        }
    }
    assert(marks.size() == 22);
    return marks;
}

bool coprime(const Picture& marks, int a, int d, int modulus, bool skip_top = false) {
    for (Clue c : marks) {
        if (skip_top && c.row == 0) continue;
        if (std::gcd(a + c.offset(d), modulus) != 1) return false;
    }
    return true;
}

// Check every (a,D) pair modulo 210, then lift to 30,030.
// Dropping one clue can free the step modulo 7.
using Starts = std::array<std::vector<int>, wheel / 30>;
Starts starts_by_step(const Picture& marks) {
    Starts starts;
    int classes = 0;
    for (int step = 0; step < 210; ++step) {
        for (int base = first_regular; base < first_regular + 210; ++base) {
            if (!coprime(marks, base, step, 210)) continue;
            assert(step%30 == 0);
            if (marks.size() == 22) assert(step == 0);
            for (int d = step; d < wheel; d += 210) {
                for (int a = base; a < first_regular + wheel; a += 210) {
                    if (!coprime(marks, a, d, wheel / 210)) continue;
                    starts[d / 30].push_back(a);
                    ++classes;
                }
            }
        }
    }
    if (marks.size() == 22) assert(classes == 2610);
    return starts;
}

// For fixed d, a word tests 64 starts spaced by the wheel. Consecutive
// words begin width apart. Since width is invertible modulo p, the words
// repeat every p blocks and we can begin reading at any starting residue.
class Filter {
    int p;
    int inverse = 1;
    std::vector<std::array<Word, blocks + filters.back()>> rows;

public:
    Filter(int divisor, const Picture& marks) : p(divisor), rows(p) {
        while (inverse * (width % p) % p != 1) ++inverse;
        for (int d = 0; d < p; ++d) {
            std::array<bool, filters.back()> blocked{};
            for (Clue c : marks) blocked[(p - c.offset(d) % p) % p] = true;
            auto& row = rows[d];
            for (int j = 0; j < p; ++j) {
                Word bits = 0;
                for (int k = 0; k < 64; ++k) {
                    if (!blocked[(j*width + k*wheel) % p]) bits |= Word{1} << k;
                }
                row[j] = bits;
            }
            for (int j = p; j < blocks + p; ++j) row[j] = row[j-p];
        }
    }

    const Word* stream(int a, int d) const {
        return rows[d % p].data() + (a * inverse) % p;
    }
};

struct Scan {
    const Sieve& sieve;
    const Picture& marks;
    std::uint64_t small = 0, regular = 0, tested = 0, survivors = 0;
    int last = 0;
    std::vector<std::pair<int, int>> rivals{};
    std::vector<std::tuple<int, int, int>> matches{};
    std::ostream* records = nullptr;
    int dropped = -1;

    void inspect(int a, int d) {
        ++tested;
        for (Clue c : marks)
            if (!sieve.survives(a + c.offset(d))) return;
        ++survivors;
        int least = limit;
        for (Clue c : marks) {
            int n = a + c.offset(d);
            if (!sieve.prime(n)) least = std::min(least, sieve.least_factor(n));
        }
        if (records) {
            if (dropped >= 0) *records << dropped << ' ';
            *records << a << ' ' << d << ' ' << (least == limit ? 0 : least) << '\n';
        }
        if (least < limit) {
            if (least > last) {
                rivals.clear();
                last = least;
            }
            if (least == last) rivals.emplace_back(a, d);
            return;
        }
        int centers = 0;
        for (int r = 0; r < 13; ++r)
            if (sieve.prime(a + r*d)) centers |= 1 << r;
        matches.emplace_back(a, d, centers);
    }

    void run() {
        // Below 60, ignore the entire top row during wheel construction.
        // Every later row starts at 14 or higher even at the smallest D.
        // Use the actual sieve on all marks, including potential equalities.
        for (int a = 7; a < first_regular; ++a) {
            for (int base = 13; base < 13 + wheel; ++base) {
                if (!coprime(marks, a, base, wheel, true)) continue;
                for (int d = base; a + 12*d + 6 <= limit; d += wheel) {
                    ++small;
                    inspect(a, d);
                }
            }
        }
        const Starts starts = starts_by_step(marks);
        std::vector<Filter> tables;
        for (int p : filters) tables.emplace_back(p, marks);
        std::array<Word, blocks> bits;
        int increment = marks.size() == 22 ? 210 : 30;
        for (int d = increment; d <= max_step; d += increment) {
            const int end = limit - 12*d - 6;
            for (int a : starts[d / 30 % starts.size()]) {
                if (a > end) continue;
                const int count = 1 + (end - a) / wheel;
                regular += count;
                const int size = (count + 63) / 64;
                std::array<const Word*, filters.size()> masks;
                for (unsigned i = 0; i < masks.size(); ++i)
                    masks[i] = tables[i].stream(a, d);
                for (int j = 0; j < size; ++j) {
                    Word word = ~Word{0};
                    for (const Word* mask : masks) word &= mask[j];
                    bits[j] = word;
                }
                if (count % 64) bits[size-1] &= (Word{1} << (count % 64)) - 1;
                for (int j = 0; j < size; ++j) {
                    for (Word word = bits[j]; word; word &= word - 1)
                        inspect(a + j*width + __builtin_ctzll(word)*wheel, d);
                }
            }
        }
    }

    void report() {
        std::sort(matches.begin(), matches.end());
        std::sort(rivals.begin(), rivals.end());
        std::cerr << "small " << small << " regular through 13 " << regular
                  << " bitmap checks " << tested << " through 997 " << survivors
                  << " matches " << matches.size() << " last divisor " << last << '\n';
        for (auto [a, d] : rivals) std::cerr << "last rival " << a << ' ' << d << '\n';
        for (auto [a, d, mask] : matches) std::cout << a << ' ' << d << ' ' << mask << '\n';
    }
};
} // namespace

int main(int argc, char** argv) {
    std::ofstream records;
    if (argc >= 2 && std::string(argv[1]) == "--erase") {
        if (argc > 5) return 1;
        int count = argc >= 3 ? std::stoi(argv[2]) : 22;
        int op = argc >= 4 ? std::stoi(argv[3]) : 0;
        assert(0 < count && count <= 22 && 0 <= op && op < 4);
        if (argc == 5) {
            records.open(argv[4]);
            assert(records);
        }
        const Sieve sieve;
        const Picture all = picture(sieve,op);
        for (int drop = 0; drop < count; ++drop) {
            Picture marks = all;
            marks.erase(marks.begin()+drop);
            Scan scan{sieve,marks};
            if (records.is_open()) scan.records = &records;
            scan.dropped = drop;
            scan.run();
            std::cerr << drop << ' ' << scan.regular << ' ' << scan.tested << ' '
                      << scan.survivors << ' ' << scan.matches.size() << '\n';
            for (auto [a,d,mask] : scan.matches)
                std::cout << drop << ' ' << a << ' ' << d << ' ' << mask << '\n';
        }
        if (records.is_open()) {
            records.close();
            assert(records);
        }
        return 0;
    }
    if (argc > 3) return 1;
    int op = 0;
    if (argc >= 2) {
        if (argv[1][0] < '0' || argv[1][0] > '3' || argv[1][1]) return 1;
        op = argv[1][0] - '0';
    }
    const Sieve sieve;
    const Picture marks = picture(sieve, op);
    Scan scan{sieve, marks};
    if (argc == 3) {
        records.open(argv[2]);
        assert(records);
        scan.records = &records;
    }
    scan.run();
    if (argc == 3) {
        records.close();
        assert(records);
    }
    scan.report();
}
